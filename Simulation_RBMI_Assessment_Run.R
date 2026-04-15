library(cmdstanr)
library(dplyr)
library(posterior)
library(mvtnorm)
library(parallel)
library(pbapply)


KeepCmdStanFiles <- FALSE
KeepFailedCmdStanFiles <- TRUE
WriteRawTables <- TRUE

if (is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
  stop("CmdStan is not set up. Run set_cmdstan_path() first.")
}

Sys.setenv(STAN_NUM_THREADS = 1)

SafeMean <- function(X) {
  if (length(X) == 0) {
    return(NA_real_)
  }
  
  mean(X, na.rm = TRUE)
}

SafeMax <- function(X) {
  if (length(X) == 0) {
    return(NA_real_)
  }
  
  max(X, na.rm = TRUE)
}

SafeSd <- function(X) {
  if (length(X) <= 1) {
    return(NA_real_)
  }
  
  sd(X, na.rm = TRUE)
}


ScenarioOrder <- c(
  "SparseBoundary",
  "ModerateFloor",
  "AggressiveCeiling",
  "AggressiveBothBounds"
)

ModelOrder <- c(
  "RawGaussian",
  "ContinuousBounded",
  "MixedBoundary"
)

ApplyCanonicalOrdering <- function(DataObj) {
  if (is.null(DataObj) || nrow(DataObj) == 0) {
    return(DataObj)
  }
  
  OutputObj <- DataObj
  
  if ("Scenario" %in% names(OutputObj)) {
    OutputObj$ScenarioSortOrder <- match(as.character(OutputObj$Scenario), ScenarioOrder)
    OutputObj$ScenarioSortOrder[is.na(OutputObj$ScenarioSortOrder)] <- 999L
  }
  
  if ("Model" %in% names(OutputObj)) {
    OutputObj$ModelSortOrder <- match(as.character(OutputObj$Model), ModelOrder)
    OutputObj$ModelSortOrder[is.na(OutputObj$ModelSortOrder)] <- 999L
  }
  
  if ("Treatment" %in% names(OutputObj)) {
    TreatmentValue <- as.character(OutputObj$Treatment)
    OutputObj$TreatmentSortOrder <- dplyr::case_when(
      TreatmentValue %in% c("0", "Reference") ~ 1L,
      TreatmentValue %in% c("1", "Active") ~ 2L,
      TRUE ~ 999L
    )
  }
  
  if ("Boundary" %in% names(OutputObj)) {
    OutputObj$BoundarySortOrder <- match(as.character(OutputObj$Boundary), c("Lower", "Upper"))
    OutputObj$BoundarySortOrder[is.na(OutputObj$BoundarySortOrder)] <- 999L
  }
  
  if ("Parameter" %in% names(OutputObj)) {
    ParameterValue <- as.character(OutputObj$Parameter)
    OutputObj$ParameterSortOrder <- dplyr::case_when(
      ParameterValue %in% c("Alpha", "$\\alpha_t$") ~ 1L,
      ParameterValue %in% c("Delta", "$\\delta_t$") ~ 2L,
      TRUE ~ 999L
    )
  }
  
  SortNames <- intersect(
    c(
      "InputId",
      "ScenarioSet",
      "ScenarioSortOrder",
      "Scenario",
      "ModelSortOrder",
      "Model",
      "ParameterSortOrder",
      "Parameter",
      "TreatmentSortOrder",
      "Treatment",
      "BoundarySortOrder",
      "Boundary",
      "Visit",
      "Index",
      "Simulation"
    ),
    names(OutputObj)
  )
  
  if (length(SortNames) > 0) {
    OutputObj <- OutputObj %>%
      arrange(across(all_of(SortNames)))
  }
  
  OutputObj %>%
    select(-any_of(c(
      "ScenarioSortOrder",
      "ModelSortOrder",
      "TreatmentSortOrder",
      "BoundarySortOrder",
      "ParameterSortOrder"
    )))
}

BuildFailureSummary <- function(SimulationStatus) {
  if (is.null(SimulationStatus) || nrow(SimulationStatus) == 0 || !("Success" %in% names(SimulationStatus))) {
    return(data.frame())
  }
  
  FailureTable <- SimulationStatus %>%
    filter(!Success) %>%
    group_by(InputId, ScenarioSet, Scenario, Model, ErrorMessage) %>%
    summarise(
      FailureCount = n(),
      .groups = "drop"
    )
  
  ApplyCanonicalOrdering(FailureTable)
}

ClipProbability <- function(ProbVec, Epsilon = 1e-8) {
  pmin(pmax(ProbVec, Epsilon), 1 - Epsilon)
}

StabilizeCovariance <- function(SigmaMat, Epsilon = 1e-8) {
  SigmaMat <- (SigmaMat + t(SigmaMat)) / 2
  EigenDecomp <- eigen(SigmaMat, symmetric = TRUE)
  EigenValues <- pmax(EigenDecomp$values, Epsilon)
  SigmaMat <- EigenDecomp$vectors %*% diag(EigenValues, nrow = length(EigenValues)) %*% t(EigenDecomp$vectors)
  SigmaMat <- (SigmaMat + t(SigmaMat)) / 2
  SigmaMat
}

BuildArOneCorrelation <- function(TVisits, Rho) {
  Rho <- min(max(Rho, -0.95), 0.95)
  IndexVec <- seq_len(TVisits)
  Rho^abs(outer(IndexVec, IndexVec, "-"))
}

BuildGaussHermiteRule <- function(NNodes = 20) {
  if (NNodes < 1) {
    stop("NNodes must be at least 1.")
  }
  
  if (NNodes == 1) {
    return(list(Nodes = 0, Weights = sqrt(pi)))
  }
  
  BetaVec <- sqrt(seq_len(NNodes - 1) / 2)
  JacobiMat <- matrix(0, nrow = NNodes, ncol = NNodes)
  
  for (I in seq_len(NNodes - 1)) {
    JacobiMat[I, I + 1] <- BetaVec[I]
    JacobiMat[I + 1, I] <- BetaVec[I]
  }
  
  EigenDecomp <- eigen(JacobiMat, symmetric = TRUE)
  OrderIndex <- order(EigenDecomp$values)
  
  list(
    Nodes = EigenDecomp$values[OrderIndex],
    Weights = sqrt(pi) * EigenDecomp$vectors[1, OrderIndex]^2
  )
}

MakeInteriorH <- function(YValue, LowerBound, UpperBound, LowerThreshold, UpperThreshold) {
  LowerProb <- pnorm(LowerThreshold)
  UpperProb <- pnorm(UpperThreshold)
  DeltaProb <- UpperProb - LowerProb
  YClamped <- min(max(YValue, LowerBound), UpperBound)
  UValue <- LowerProb + DeltaProb * ((YClamped - LowerBound) / (UpperBound - LowerBound))
  qnorm(UValue)
}

MapLatentToObserved <- function(HValue, LowerBound, UpperBound, LowerThreshold, UpperThreshold) {
  LowerProb <- pnorm(LowerThreshold)
  UpperProb <- pnorm(UpperThreshold)
  DeltaProb <- UpperProb - LowerProb
  
  if (HValue <= LowerThreshold) {
    return(LowerBound)
  }
  
  if (HValue >= UpperThreshold) {
    return(UpperBound)
  }
  
  LowerBound + (UpperBound - LowerBound) * ((pnorm(HValue) - LowerProb) / DeltaProb)
}

MakeContinuousAdjustedY <- function(YValue, LowerBound, UpperBound, ScoreStep) {
  if (YValue <= LowerBound + 1e-12) {
    return(LowerBound + ScoreStep / 2)
  }
  
  if (YValue >= UpperBound - 1e-12) {
    return(UpperBound - ScoreStep / 2)
  }
  
  YValue
}

MapObservedToContinuousH <- function(YValue, LowerBound, UpperBound, ScoreStep) {
  YAdjusted <- MakeContinuousAdjustedY(
    YValue = YValue,
    LowerBound = LowerBound,
    UpperBound = UpperBound,
    ScoreStep = ScoreStep
  )
  
  UValue <- ClipProbability((YAdjusted - LowerBound) / (UpperBound - LowerBound))
  qnorm(UValue)
}

ComputeThresholdedMean <- function(MuValue, SdValue, LowerBound, UpperBound, LowerThreshold, UpperThreshold, HermiteRule) {
  EvalPoints <- MuValue + sqrt(2) * SdValue * HermiteRule$Nodes
  MappedValues <- vapply(
    EvalPoints,
    function(HValue) {
      MapLatentToObserved(
        HValue = HValue,
        LowerBound = LowerBound,
        UpperBound = UpperBound,
        LowerThreshold = LowerThreshold,
        UpperThreshold = UpperThreshold
      )
    },
    numeric(1)
  )
  
  sum(HermiteRule$Weights * MappedValues) / sqrt(pi)
}

ComputeThresholdedMeanExact <- function(MuValue, SdValue, LowerBound, UpperBound, LowerThreshold, UpperThreshold) {
  LowerProb <- pnorm(LowerThreshold)
  UpperProb <- pnorm(UpperThreshold)
  DeltaProb <- UpperProb - LowerProb
  
  LowerMass <- pnorm((LowerThreshold - MuValue) / SdValue)
  UpperMass <- 1 - pnorm((UpperThreshold - MuValue) / SdValue)
  
  InteriorMean <- integrate(
    f = function(HValue) {
      YValue <- LowerBound + (UpperBound - LowerBound) * ((pnorm(HValue) - LowerProb) / DeltaProb)
      YValue * dnorm(HValue, mean = MuValue, sd = SdValue)
    },
    lower = LowerThreshold,
    upper = UpperThreshold,
    subdivisions = 1000L,
    rel.tol = 1e-10
  )$value
  
  LowerBound * LowerMass + UpperBound * UpperMass + InteriorMean
}

ComputeContinuousBoundedMean <- function(MuValue, SdValue, LowerBound, UpperBound) {
  LowerBound + (UpperBound - LowerBound) * pnorm(MuValue / sqrt(1 + SdValue^2))
}

BuildLatentProxyMatrix <- function(YMat, LowerBound, UpperBound, LowerThreshold, UpperThreshold, BoundaryOffset = 0.35) {
  NSubjects <- nrow(YMat)
  TVisits <- ncol(YMat)
  HMat <- matrix(NA_real_, nrow = NSubjects, ncol = TVisits)
  
  for (ISubj in seq_len(NSubjects)) {
    for (IVisit in seq_len(TVisits)) {
      YValue <- YMat[ISubj, IVisit]
      
      if (is.na(YValue)) {
        next
      }
      
      if (YValue <= LowerBound + 1e-12) {
        HMat[ISubj, IVisit] <- LowerThreshold - BoundaryOffset
      } else if (YValue >= UpperBound - 1e-12) {
        HMat[ISubj, IVisit] <- UpperThreshold + BoundaryOffset
      } else {
        HMat[ISubj, IVisit] <- MakeInteriorH(
          YValue = YValue,
          LowerBound = LowerBound,
          UpperBound = UpperBound,
          LowerThreshold = LowerThreshold,
          UpperThreshold = UpperThreshold
        )
      }
    }
  }
  
  HMat
}

BuildContinuousHMatrix <- function(YMat, LowerBound, UpperBound, ScoreStep) {
  NSubjects <- nrow(YMat)
  TVisits <- ncol(YMat)
  HMat <- matrix(NA_real_, nrow = NSubjects, ncol = TVisits)
  
  for (ISubj in seq_len(NSubjects)) {
    for (IVisit in seq_len(TVisits)) {
      YValue <- YMat[ISubj, IVisit]
      
      if (is.na(YValue)) {
        next
      }
      
      HMat[ISubj, IVisit] <- MapObservedToContinuousH(
        YValue = YValue,
        LowerBound = LowerBound,
        UpperBound = UpperBound,
        ScoreStep = ScoreStep
      )
    }
  }
  
  HMat
}

GetColumnMeans <- function(Mat) {
  apply(
    Mat,
    2,
    function(X) {
      MeanValue <- mean(X, na.rm = TRUE)
      
      if (!is.finite(MeanValue)) {
        return(0)
      }
      
      MeanValue
    }
  )
}

FillMatrixByColumnMeans <- function(Mat, ColumnMeans = NULL) {
  if (is.null(ColumnMeans)) {
    ColumnMeans <- GetColumnMeans(Mat)
  }
  
  FilledMat <- Mat
  
  for (ICol in seq_len(ncol(FilledMat))) {
    MissingIndex <- is.na(FilledMat[, ICol])
    
    if (any(MissingIndex)) {
      FilledMat[MissingIndex, ICol] <- ColumnMeans[ICol]
    }
  }
  
  FilledMat
}

BuildBalancedTreatmentVector <- function(NSubjects) {
  BaseVector <- rep(c(0L, 1L), length.out = NSubjects)
  sample(BaseVector, size = NSubjects, replace = FALSE)
}

BuildMonotoneDropoutMask <- function(NSubjects, TVisits, DropoutHazardByVisit) {
  if (length(DropoutHazardByVisit) != TVisits) {
    stop("DropoutHazardByVisit must have length TVisits.")
  }
  
  DropoutHazardByVisit <- pmin(pmax(DropoutHazardByVisit, 0), 1)
  MissingMask <- matrix(FALSE, nrow = NSubjects, ncol = TVisits)
  
  if (TVisits >= 2) {
    for (ISubj in seq_len(NSubjects)) {
      Dropped <- FALSE
      
      for (IVisit in 2:TVisits) {
        if (!Dropped) {
          DropNow <- stats::rbinom(1, size = 1, prob = DropoutHazardByVisit[IVisit]) == 1
          
          if (DropNow) {
            MissingMask[ISubj, IVisit:TVisits] <- TRUE
            Dropped <- TRUE
          }
        }
      }
    }
  }
  
  MissingMask
}

SummariseMissingMask <- function(MissingMask) {
  data.frame(
    Visit = seq_len(ncol(MissingMask)),
    MissingCount = colSums(MissingMask),
    MissingProportion = colMeans(MissingMask)
  )
}

BuildMixedStanData <- function(YMat, Treatment, LowerBound, UpperBound, LowerThreshold, UpperThreshold) {
  NSubjects <- nrow(YMat)
  TVisits <- ncol(YMat)
  MaxObs <- TVisits
  
  NObs <- integer(NSubjects)
  ObsIndex <- matrix(1L, nrow = NSubjects, ncol = MaxObs)
  ObsTypePad <- matrix(0L, nrow = NSubjects, ncol = MaxObs)
  HInteriorPad <- matrix(0, nrow = NSubjects, ncol = MaxObs)
  LowerIndexPad <- matrix(0L, nrow = NSubjects, ncol = MaxObs)
  UpperIndexPad <- matrix(0L, nrow = NSubjects, ncol = MaxObs)
  
  TotalLowerObserved <- 0L
  TotalUpperObserved <- 0L
  
  for (ISubj in seq_len(NSubjects)) {
    ObsPos <- which(!is.na(YMat[ISubj, ]))
    NObs[ISubj] <- length(ObsPos)
    
    if (NObs[ISubj] > 0) {
      ObsIndex[ISubj, seq_len(NObs[ISubj])] <- ObsPos
      
      for (J in seq_len(NObs[ISubj])) {
        YValue <- YMat[ISubj, ObsPos[J]]
        
        if (YValue <= LowerBound + 1e-12) {
          TotalLowerObserved <- TotalLowerObserved + 1L
          ObsTypePad[ISubj, J] <- 1L
          LowerIndexPad[ISubj, J] <- TotalLowerObserved
        } else if (YValue >= UpperBound - 1e-12) {
          TotalUpperObserved <- TotalUpperObserved + 1L
          ObsTypePad[ISubj, J] <- 3L
          UpperIndexPad[ISubj, J] <- TotalUpperObserved
        } else {
          ObsTypePad[ISubj, J] <- 2L
          HInteriorPad[ISubj, J] <- MakeInteriorH(
            YValue = YValue,
            LowerBound = LowerBound,
            UpperBound = UpperBound,
            LowerThreshold = LowerThreshold,
            UpperThreshold = UpperThreshold
          )
        }
      }
    }
  }
  
  list(
    NSubjects = NSubjects,
    TVisits = TVisits,
    MaxObs = MaxObs,
    Treatment = as.integer(Treatment),
    NObs = as.integer(NObs),
    ObsIndex = ObsIndex,
    ObsTypePad = ObsTypePad,
    HInteriorPad = HInteriorPad,
    LowerIndexPad = LowerIndexPad,
    UpperIndexPad = UpperIndexPad,
    TotalLowerObserved = as.integer(TotalLowerObserved),
    TotalUpperObserved = as.integer(TotalUpperObserved),
    TotalLowerObservedStan = as.integer(max(1L, TotalLowerObserved)),
    TotalUpperObservedStan = as.integer(max(1L, TotalUpperObserved)),
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold
  )
}

BuildGenericGaussianStanData <- function(ObservedMat, Treatment) {
  NSubjects <- nrow(ObservedMat)
  TVisits <- ncol(ObservedMat)
  MaxObs <- TVisits
  
  NObs <- integer(NSubjects)
  ObsIndex <- matrix(1L, nrow = NSubjects, ncol = MaxObs)
  ObsValuePad <- matrix(0, nrow = NSubjects, ncol = MaxObs)
  
  for (ISubj in seq_len(NSubjects)) {
    ObsPos <- which(!is.na(ObservedMat[ISubj, ]))
    NObs[ISubj] <- length(ObsPos)
    
    if (NObs[ISubj] > 0) {
      ObsIndex[ISubj, seq_len(NObs[ISubj])] <- ObsPos
      ObsValuePad[ISubj, seq_len(NObs[ISubj])] <- ObservedMat[ISubj, ObsPos]
    }
  }
  
  list(
    NSubjects = NSubjects,
    TVisits = TVisits,
    MaxObs = MaxObs,
    Treatment = as.integer(Treatment),
    NObs = as.integer(NObs),
    ObsIndex = ObsIndex,
    ObsValuePad = ObsValuePad
  )
}

MakeMixedStanInitFunction <- function(YMat, Treatment, StanData, LowerBound, UpperBound, LowerThreshold, UpperThreshold, BoundaryOffset = 0.35) {
  HMat <- BuildLatentProxyMatrix(
    YMat = YMat,
    LowerBound = LowerBound,
    UpperBound = UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold,
    BoundaryOffset = BoundaryOffset
  )
  
  TVisits <- ncol(HMat)
  ColumnMeans <- GetColumnMeans(HMat)
  HFilled <- FillMatrixByColumnMeans(HMat, ColumnMeans = ColumnMeans)
  
  ControlMask <- Treatment == 0L
  TreatedMask <- Treatment == 1L
  
  AlphaInit <- numeric(TVisits)
  DeltaInit <- numeric(TVisits)
  
  for (IVisit in seq_len(TVisits)) {
    ControlMean <- mean(HMat[ControlMask, IVisit], na.rm = TRUE)
    TreatedMean <- mean(HMat[TreatedMask, IVisit], na.rm = TRUE)
    OverallMean <- ColumnMeans[IVisit]
    
    if (!is.finite(ControlMean)) {
      ControlMean <- OverallMean
    }
    
    if (!is.finite(TreatedMean)) {
      TreatedMean <- OverallMean
    }
    
    AlphaInit[IVisit] <- ControlMean
    DeltaInit[IVisit] <- TreatedMean - ControlMean
  }
  
  SigmaScaleInit <- apply(HFilled, 2, sd)
  SigmaScaleInit[!is.finite(SigmaScaleInit)] <- 0.75
  SigmaScaleInit <- pmax(SigmaScaleInit, 0.15)
  
  BaseLowerInit <- rep(LowerThreshold - BoundaryOffset, StanData$TotalLowerObservedStan)
  BaseUpperInit <- rep(UpperThreshold + BoundaryOffset, StanData$TotalUpperObservedStan)
  LCorrInit <- diag(1, TVisits)
  
  function(chain_id = 1) {
    list(
      Alpha = AlphaInit + stats::rnorm(TVisits, mean = 0, sd = 0.03),
      Delta = DeltaInit + stats::rnorm(TVisits, mean = 0, sd = 0.03),
      SigmaScale = pmax(
        SigmaScaleInit * exp(stats::rnorm(TVisits, mean = 0, sd = 0.02)),
        0.15
      ),
      LCorr = LCorrInit,
      HLower = BaseLowerInit - abs(stats::rnorm(StanData$TotalLowerObservedStan, mean = 0, sd = 0.03)),
      HUpper = BaseUpperInit + abs(stats::rnorm(StanData$TotalUpperObservedStan, mean = 0, sd = 0.03))
    )
  }
}

MakeGenericGaussianInitFunction <- function(ObservedMat, Treatment) {
  TVisits <- ncol(ObservedMat)
  ColumnMeans <- GetColumnMeans(ObservedMat)
  FilledMat <- FillMatrixByColumnMeans(ObservedMat, ColumnMeans = ColumnMeans)
  
  ControlMask <- Treatment == 0L
  TreatedMask <- Treatment == 1L
  
  AlphaInit <- numeric(TVisits)
  DeltaInit <- numeric(TVisits)
  
  for (IVisit in seq_len(TVisits)) {
    ControlMean <- mean(ObservedMat[ControlMask, IVisit], na.rm = TRUE)
    TreatedMean <- mean(ObservedMat[TreatedMask, IVisit], na.rm = TRUE)
    OverallMean <- ColumnMeans[IVisit]
    
    if (!is.finite(ControlMean)) {
      ControlMean <- OverallMean
    }
    
    if (!is.finite(TreatedMean)) {
      TreatedMean <- OverallMean
    }
    
    AlphaInit[IVisit] <- ControlMean
    DeltaInit[IVisit] <- TreatedMean - ControlMean
  }
  
  SigmaScaleInit <- apply(FilledMat, 2, sd)
  SigmaScaleInit[!is.finite(SigmaScaleInit)] <- 0.75
  SigmaScaleInit <- pmax(SigmaScaleInit, 0.15)
  LCorrInit <- diag(1, TVisits)
  
  function(chain_id = 1) {
    list(
      Alpha = AlphaInit + stats::rnorm(TVisits, mean = 0, sd = 0.03),
      Delta = DeltaInit + stats::rnorm(TVisits, mean = 0, sd = 0.03),
      SigmaScale = pmax(
        SigmaScaleInit * exp(stats::rnorm(TVisits, mean = 0, sd = 0.02)),
        0.15
      ),
      LCorr = LCorrInit
    )
  }
}

SolveControlLatentMoments <- function(ControlLowerProb, ControlUpperProb, LowerThreshold, UpperThreshold, Epsilon = 1e-4) {
  ControlLowerProb <- ClipProbability(ControlLowerProb, Epsilon = Epsilon)
  ControlUpperProb <- ClipProbability(ControlUpperProb, Epsilon = Epsilon)
  
  if (any(ControlLowerProb + ControlUpperProb >= 1 - Epsilon)) {
    stop("Each visit must satisfy ControlLowerProb + ControlUpperProb < 1.")
  }
  
  ZLower <- qnorm(ControlLowerProb)
  ZUpper <- qnorm(1 - ControlUpperProb)
  Denominator <- ZUpper - ZLower
  
  if (any(Denominator <= 0)) {
    stop("Invalid boundary probabilities produced a nonpositive denominator.")
  }
  
  SigmaSd <- (UpperThreshold - LowerThreshold) / Denominator
  Alpha <- LowerThreshold - SigmaSd * ZLower
  
  list(
    Alpha = Alpha,
    SigmaSd = SigmaSd,
    ControlLowerProb = ControlLowerProb,
    ControlUpperProb = ControlUpperProb
  )
}

ComputeBoundaryProbabilities <- function(AlphaVec, DeltaVec, SigmaMat, LowerThreshold, UpperThreshold) {
  TVisits <- length(AlphaVec)
  SigmaDiag <- diag(SigmaMat)
  OutputList <- vector("list", 2 * TVisits)
  Counter <- 1L
  
  for (TreatmentValue in 0:1) {
    MuVec <- AlphaVec + TreatmentValue * DeltaVec
    
    for (IVisit in seq_len(TVisits)) {
      SdValue <- sqrt(SigmaDiag[IVisit])
      LowerProb <- pnorm((LowerThreshold - MuVec[IVisit]) / SdValue)
      UpperProb <- 1 - pnorm((UpperThreshold - MuVec[IVisit]) / SdValue)
      
      OutputList[[Counter]] <- data.frame(
        Treatment = TreatmentValue,
        Visit = IVisit,
        LowerProb = LowerProb,
        UpperProb = UpperProb
      )
      Counter <- Counter + 1L
    }
  }
  
  bind_rows(OutputList)
}

CreateScenarioFromProbabilities <- function(ControlLowerProb, ControlUpperProb, StandardizedShift, Rho, LowerThreshold, UpperThreshold) {
  TVisits <- length(ControlLowerProb)
  
  if (length(ControlUpperProb) != TVisits) {
    stop("ControlLowerProb and ControlUpperProb must have the same length.")
  }
  
  if (length(StandardizedShift) != TVisits) {
    stop("StandardizedShift must have the same length as the probability vectors.")
  }
  
  ControlSolution <- SolveControlLatentMoments(
    ControlLowerProb = ControlLowerProb,
    ControlUpperProb = ControlUpperProb,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold
  )
  
  CorrMat <- BuildArOneCorrelation(TVisits = TVisits, Rho = Rho)
  DMat <- diag(ControlSolution$SigmaSd, nrow = TVisits)
  SigmaMat <- DMat %*% CorrMat %*% DMat
  SigmaMat <- StabilizeCovariance(SigmaMat, Epsilon = 1e-8)
  DeltaVec <- StandardizedShift * ControlSolution$SigmaSd
  
  BoundaryTruth <- ComputeBoundaryProbabilities(
    AlphaVec = ControlSolution$Alpha,
    DeltaVec = DeltaVec,
    SigmaMat = SigmaMat,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold
  )
  
  ScenarioCheck <- data.frame(
    Visit = seq_len(TVisits),
    ControlLowerInput = ControlLowerProb,
    ControlUpperInput = ControlUpperProb,
    ControlLowerImplied = BoundaryTruth$LowerProb[BoundaryTruth$Treatment == 0],
    ControlUpperImplied = BoundaryTruth$UpperProb[BoundaryTruth$Treatment == 0],
    TreatedLowerImplied = BoundaryTruth$LowerProb[BoundaryTruth$Treatment == 1],
    TreatedUpperImplied = BoundaryTruth$UpperProb[BoundaryTruth$Treatment == 1],
    StandardizedShift = StandardizedShift,
    Delta = DeltaVec,
    SigmaSd = ControlSolution$SigmaSd
  )
  
  list(
    Alpha = ControlSolution$Alpha,
    Delta = DeltaVec,
    Sigma = SigmaMat,
    BoundaryTruth = BoundaryTruth,
    ScenarioCheck = ScenarioCheck
  )
}

ComputeScenarioTruthObservedScale <- function(ScenarioObject, LowerBound, UpperBound, LowerThreshold, UpperThreshold) {
  TVisits <- length(ScenarioObject$Alpha)
  SigmaDiag <- diag(ScenarioObject$Sigma)
  MeanTruthList <- vector("list", 2 * TVisits)
  Counter <- 1L
  
  for (TreatmentValue in 0:1) {
    MuVec <- ScenarioObject$Alpha + TreatmentValue * ScenarioObject$Delta
    
    for (IVisit in seq_len(TVisits)) {
      SdValue <- sqrt(SigmaDiag[IVisit])
      MeanTruthList[[Counter]] <- data.frame(
        Treatment = TreatmentValue,
        Visit = IVisit,
        TrueMean = ComputeThresholdedMeanExact(
          MuValue = MuVec[IVisit],
          SdValue = SdValue,
          LowerBound = LowerBound,
          UpperBound = UpperBound,
          LowerThreshold = LowerThreshold,
          UpperThreshold = UpperThreshold
        )
      )
      Counter <- Counter + 1L
    }
  }
  
  MeanTruthTable <- bind_rows(MeanTruthList)
  ContrastTruthTable <- MeanTruthTable %>%
    group_by(Visit) %>%
    summarise(
      TrueContrast = TrueMean[Treatment == 1] - TrueMean[Treatment == 0],
      .groups = "drop"
    )
  
  list(
    MeanTruthTable = MeanTruthTable,
    ContrastTruthTable = ContrastTruthTable,
    BoundaryTruthTable = ScenarioObject$BoundaryTruth
  )
}

SimulateMixedDataset <- function(AlphaVec, DeltaVec, SigmaMat, Treatment, MissingMask, LowerBound, UpperBound, LowerThreshold, UpperThreshold) {
  NSubjects <- length(Treatment)
  TVisits <- length(AlphaVec)
  YMat <- matrix(NA_real_, nrow = NSubjects, ncol = TVisits)
  
  for (ISubj in seq_len(NSubjects)) {
    MuVec <- AlphaVec + Treatment[ISubj] * DeltaVec
    HVec <- as.numeric(mvtnorm::rmvnorm(1, mean = MuVec, sigma = SigmaMat))
    
    for (IVisit in seq_len(TVisits)) {
      YMat[ISubj, IVisit] <- MapLatentToObserved(
        HValue = HVec[IVisit],
        LowerBound = LowerBound,
        UpperBound = UpperBound,
        LowerThreshold = LowerThreshold,
        UpperThreshold = UpperThreshold
      )
    }
  }
  
  YMat[MissingMask] <- NA_real_
  YMat
}

ExtractSigmaArray <- function(FitObject, TVisits) {
  SigmaDraws <- posterior::as_draws_matrix(FitObject$draws("Sigma"))
  NSavedDraws <- nrow(SigmaDraws)
  SigmaArray <- array(NA_real_, dim = c(NSavedDraws, TVisits, TVisits))
  
  for (IDraw in seq_len(NSavedDraws)) {
    for (IRow in seq_len(TVisits)) {
      for (ICol in seq_len(TVisits)) {
        SigmaArray[IDraw, IRow, ICol] <- SigmaDraws[IDraw, paste0("Sigma[", IRow, ",", ICol, "]")]
      }
    }
  }
  
  SigmaArray
}

ExtractCoreDraws <- function(FitObject, TVisits) {
  list(
    AlphaDraws = posterior::as_draws_matrix(FitObject$draws("Alpha")),
    DeltaDraws = posterior::as_draws_matrix(FitObject$draws("Delta")),
    SigmaArray = ExtractSigmaArray(FitObject, TVisits = TVisits)
  )
}

ComputeObservedMeanDrawArray <- function(ModelName, AlphaDraws, DeltaDraws, SigmaArray, SettingsList, HermiteRule) {
  NSavedDraws <- nrow(AlphaDraws)
  TVisits <- ncol(AlphaDraws)
  MeanArray <- array(0, dim = c(NSavedDraws, 2, TVisits))
  
  for (TreatmentValue in 0:1) {
    for (IVisit in seq_len(TVisits)) {
      MuVec <- AlphaDraws[, IVisit] + TreatmentValue * DeltaDraws[, IVisit]
      SdVec <- sqrt(SigmaArray[, IVisit, IVisit])
      
      if (ModelName == "MixedBoundary") {
        MeanVec <- vapply(
          seq_len(NSavedDraws),
          function(IDraw) {
            ComputeThresholdedMean(
              MuValue = MuVec[IDraw],
              SdValue = SdVec[IDraw],
              LowerBound = SettingsList$LowerBound,
              UpperBound = SettingsList$UpperBound,
              LowerThreshold = SettingsList$LowerThreshold,
              UpperThreshold = SettingsList$UpperThreshold,
              HermiteRule = HermiteRule
            )
          },
          numeric(1)
        )
      } else if (ModelName == "RawGaussian") {
        MeanVec <- MuVec
      } else if (ModelName == "ContinuousBounded") {
        MeanVec <- ComputeContinuousBoundedMean(
          MuValue = MuVec,
          SdValue = SdVec,
          LowerBound = SettingsList$LowerBound,
          UpperBound = SettingsList$UpperBound
        )
      } else {
        stop("Unknown model name in ComputeObservedMeanDrawArray.")
      }
      
      MeanArray[, TreatmentValue + 1, IVisit] <- MeanVec
    }
  }
  
  MeanArray
}

ComputeBoundaryDrawArray <- function(ModelName, AlphaDraws, DeltaDraws, SigmaArray, SettingsList) {
  NSavedDraws <- nrow(AlphaDraws)
  TVisits <- ncol(AlphaDraws)
  LowerArray <- array(0, dim = c(NSavedDraws, 2, TVisits))
  UpperArray <- array(0, dim = c(NSavedDraws, 2, TVisits))
  
  if (ModelName == "MixedBoundary") {
    for (TreatmentValue in 0:1) {
      for (IVisit in seq_len(TVisits)) {
        MuVec <- AlphaDraws[, IVisit] + TreatmentValue * DeltaDraws[, IVisit]
        SdVec <- sqrt(SigmaArray[, IVisit, IVisit])
        LowerArray[, TreatmentValue + 1, IVisit] <- pnorm((SettingsList$LowerThreshold - MuVec) / SdVec)
        UpperArray[, TreatmentValue + 1, IVisit] <- 1 - pnorm((SettingsList$UpperThreshold - MuVec) / SdVec)
      }
    }
  }
  
  list(LowerArray = LowerArray, UpperArray = UpperArray)
}

ComputeSupportViolationDrawArray <- function(ModelName, AlphaDraws, DeltaDraws, SigmaArray, SettingsList) {
  NSavedDraws <- nrow(AlphaDraws)
  TVisits <- ncol(AlphaDraws)
  LowerArray <- array(0, dim = c(NSavedDraws, 2, TVisits))
  UpperArray <- array(0, dim = c(NSavedDraws, 2, TVisits))
  
  if (ModelName == "RawGaussian") {
    for (TreatmentValue in 0:1) {
      for (IVisit in seq_len(TVisits)) {
        MuVec <- AlphaDraws[, IVisit] + TreatmentValue * DeltaDraws[, IVisit]
        SdVec <- sqrt(SigmaArray[, IVisit, IVisit])
        LowerArray[, TreatmentValue + 1, IVisit] <- pnorm((SettingsList$LowerBound - MuVec) / SdVec)
        UpperArray[, TreatmentValue + 1, IVisit] <- 1 - pnorm((SettingsList$UpperBound - MuVec) / SdVec)
      }
    }
  }
  
  list(LowerArray = LowerArray, UpperArray = UpperArray)
}

ExtractStudy1VectorRecovery <- function(FitObject, VariableName, TrueVector, ScenarioName, SimulationId) {
  SummaryTable <- FitObject$summary(variables = VariableName)
  DrawsMatrix <- posterior::as_draws_matrix(FitObject$draws(variables = VariableName))
  Q025 <- apply(DrawsMatrix, 2, quantile, probs = 0.025)
  Q975 <- apply(DrawsMatrix, 2, quantile, probs = 0.975)
  
  data.frame(
    Scenario = ScenarioName,
    Simulation = SimulationId,
    Parameter = VariableName,
    Index = seq_len(nrow(SummaryTable)),
    TrueValue = TrueVector,
    PosteriorMean = SummaryTable$mean,
    PosteriorSd = SummaryTable$sd,
    Q025 = as.numeric(Q025),
    Q975 = as.numeric(Q975),
    Bias = SummaryTable$mean - TrueVector,
    Covered95 = as.numeric(Q025) <= TrueVector & as.numeric(Q975) >= TrueVector,
    Rhat = SummaryTable$rhat,
    EssBulk = SummaryTable$ess_bulk,
    EssTail = SummaryTable$ess_tail
  )
}

ExtractStudy1SigmaRecovery <- function(SigmaArray, SigmaTrue, ScenarioName, SimulationId) {
  PosteriorMeanSigma <- apply(SigmaArray, c(2, 3), mean)
  
  data.frame(
    Scenario = ScenarioName,
    Simulation = SimulationId,
    FrobeniusError = sqrt(sum((PosteriorMeanSigma - SigmaTrue)^2)),
    MeanDiagonalBias = mean(diag(PosteriorMeanSigma) - diag(SigmaTrue)),
    MaxAbsoluteSigmaError = max(abs(PosteriorMeanSigma - SigmaTrue))
  )
}

ExtractStudy1BoundaryRecovery <- function(CoreDraws, BoundaryTruth, SettingsList, ScenarioName, SimulationId) {
  NSavedDraws <- nrow(CoreDraws$AlphaDraws)
  OutputList <- vector("list", nrow(BoundaryTruth))
  
  for (IRow in seq_len(nrow(BoundaryTruth))) {
    TreatmentValue <- BoundaryTruth$Treatment[IRow]
    VisitValue <- BoundaryTruth$Visit[IRow]
    MuVec <- CoreDraws$AlphaDraws[, VisitValue] + TreatmentValue * CoreDraws$DeltaDraws[, VisitValue]
    SdVec <- sqrt(CoreDraws$SigmaArray[, VisitValue, VisitValue])
    
    LowerVec <- pnorm((SettingsList$LowerThreshold - MuVec) / SdVec)
    UpperVec <- 1 - pnorm((SettingsList$UpperThreshold - MuVec) / SdVec)
    
    LowerQuantiles <- quantile(LowerVec, probs = c(0.025, 0.975), names = FALSE)
    UpperQuantiles <- quantile(UpperVec, probs = c(0.025, 0.975), names = FALSE)
    
    OutputList[[IRow]] <- data.frame(
      Scenario = ScenarioName,
      Simulation = SimulationId,
      Treatment = TreatmentValue,
      Visit = VisitValue,
      TrueLowerProb = BoundaryTruth$LowerProb[IRow],
      MeanEstimatedLowerProb = mean(LowerVec),
      LowerBias = mean(LowerVec) - BoundaryTruth$LowerProb[IRow],
      CoveredLower95 = LowerQuantiles[1] <= BoundaryTruth$LowerProb[IRow] & LowerQuantiles[2] >= BoundaryTruth$LowerProb[IRow],
      TrueUpperProb = BoundaryTruth$UpperProb[IRow],
      MeanEstimatedUpperProb = mean(UpperVec),
      UpperBias = mean(UpperVec) - BoundaryTruth$UpperProb[IRow],
      CoveredUpper95 = UpperQuantiles[1] <= BoundaryTruth$UpperProb[IRow] & UpperQuantiles[2] >= BoundaryTruth$UpperProb[IRow]
    )
  }
  
  bind_rows(OutputList)
}

ExtractStudy2ObservedMeanRecovery <- function(MeanArray, TruthTable, ScenarioName, SimulationId, ModelName) {
  OutputList <- vector("list", nrow(TruthTable))
  
  for (IRow in seq_len(nrow(TruthTable))) {
    TreatmentValue <- TruthTable$Treatment[IRow]
    VisitValue <- TruthTable$Visit[IRow]
    DrawVec <- MeanArray[, TreatmentValue + 1, VisitValue]
    Quantiles <- quantile(DrawVec, probs = c(0.025, 0.975), names = FALSE)
    TrueValue <- TruthTable$TrueMean[IRow]
    
    OutputList[[IRow]] <- data.frame(
      Scenario = ScenarioName,
      Simulation = SimulationId,
      Model = ModelName,
      Treatment = TreatmentValue,
      Visit = VisitValue,
      TrueValue = TrueValue,
      PosteriorMean = mean(DrawVec),
      PosteriorSd = sd(DrawVec),
      Q025 = Quantiles[1],
      Q975 = Quantiles[2],
      Bias = mean(DrawVec) - TrueValue,
      Covered95 = Quantiles[1] <= TrueValue & Quantiles[2] >= TrueValue
    )
  }
  
  bind_rows(OutputList)
}

ExtractStudy2ContrastRecovery <- function(MeanArray, TruthTable, ScenarioName, SimulationId, ModelName) {
  OutputList <- vector("list", nrow(TruthTable))
  
  for (IRow in seq_len(nrow(TruthTable))) {
    VisitValue <- TruthTable$Visit[IRow]
    DrawVec <- MeanArray[, 2, VisitValue] - MeanArray[, 1, VisitValue]
    Quantiles <- quantile(DrawVec, probs = c(0.025, 0.975), names = FALSE)
    TrueValue <- TruthTable$TrueContrast[IRow]
    
    OutputList[[IRow]] <- data.frame(
      Scenario = ScenarioName,
      Simulation = SimulationId,
      Model = ModelName,
      Visit = VisitValue,
      TrueValue = TrueValue,
      PosteriorMean = mean(DrawVec),
      PosteriorSd = sd(DrawVec),
      Q025 = Quantiles[1],
      Q975 = Quantiles[2],
      Bias = mean(DrawVec) - TrueValue,
      Covered95 = Quantiles[1] <= TrueValue & Quantiles[2] >= TrueValue
    )
  }
  
  bind_rows(OutputList)
}

ExtractStudy2BoundaryRecovery <- function(BoundaryArrayList, TruthTable, ScenarioName, SimulationId, ModelName) {
  OutputList <- vector("list", nrow(TruthTable))
  
  for (IRow in seq_len(nrow(TruthTable))) {
    TreatmentValue <- TruthTable$Treatment[IRow]
    VisitValue <- TruthTable$Visit[IRow]
    LowerVec <- BoundaryArrayList$LowerArray[, TreatmentValue + 1, VisitValue]
    UpperVec <- BoundaryArrayList$UpperArray[, TreatmentValue + 1, VisitValue]
    LowerQuantiles <- quantile(LowerVec, probs = c(0.025, 0.975), names = FALSE)
    UpperQuantiles <- quantile(UpperVec, probs = c(0.025, 0.975), names = FALSE)
    
    TrueLowerProb <- TruthTable$LowerProb[IRow]
    TrueUpperProb <- TruthTable$UpperProb[IRow]
    
    OutputList[[IRow]] <- data.frame(
      Scenario = ScenarioName,
      Simulation = SimulationId,
      Model = ModelName,
      Treatment = TreatmentValue,
      Visit = VisitValue,
      TrueLowerProb = TrueLowerProb,
      MeanEstimatedLowerProb = mean(LowerVec),
      LowerBias = mean(LowerVec) - TrueLowerProb,
      CoveredLower95 = LowerQuantiles[1] <= TrueLowerProb & LowerQuantiles[2] >= TrueLowerProb,
      TrueUpperProb = TrueUpperProb,
      MeanEstimatedUpperProb = mean(UpperVec),
      UpperBias = mean(UpperVec) - TrueUpperProb,
      CoveredUpper95 = UpperQuantiles[1] <= TrueUpperProb & UpperQuantiles[2] >= TrueUpperProb
    )
  }
  
  bind_rows(OutputList)
}

ExtractStudy2SupportViolationSummary <- function(SupportArrayList, ScenarioName, SimulationId, ModelName) {
  TVisits <- dim(SupportArrayList$LowerArray)[3]
  OutputList <- vector("list", 2 * TVisits)
  Counter <- 1L
  
  for (TreatmentValue in 0:1) {
    for (IVisit in seq_len(TVisits)) {
      LowerVec <- SupportArrayList$LowerArray[, TreatmentValue + 1, IVisit]
      UpperVec <- SupportArrayList$UpperArray[, TreatmentValue + 1, IVisit]
      LowerQuantiles <- quantile(LowerVec, probs = c(0.025, 0.975), names = FALSE)
      UpperQuantiles <- quantile(UpperVec, probs = c(0.025, 0.975), names = FALSE)
      
      OutputList[[Counter]] <- data.frame(
        Scenario = ScenarioName,
        Simulation = SimulationId,
        Model = ModelName,
        Treatment = TreatmentValue,
        Visit = IVisit,
        MeanLowerViolationProb = mean(LowerVec),
        Q025LowerViolationProb = LowerQuantiles[1],
        Q975LowerViolationProb = LowerQuantiles[2],
        MeanUpperViolationProb = mean(UpperVec),
        Q025UpperViolationProb = UpperQuantiles[1],
        Q975UpperViolationProb = UpperQuantiles[2]
      )
      Counter <- Counter + 1L
    }
  }
  
  bind_rows(OutputList)
}

ExtractFitDiagnostics <- function(FitObject, ScenarioName, SimulationId, ModelName) {
  SamplerDiagnostics <- FitObject$sampler_diagnostics()
  DivergentCount <- NA_integer_
  
  if (!is.null(SamplerDiagnostics)) {
    DiagnosticDims <- dim(SamplerDiagnostics)
    DiagnosticNames <- dimnames(SamplerDiagnostics)
    
    if (length(DiagnosticDims) == 4) {
      if (!is.null(DiagnosticNames[[4]]) && "divergent__" %in% DiagnosticNames[[4]]) {
        DivergentCount <- sum(SamplerDiagnostics[, , , "divergent__"], na.rm = TRUE)
      }
    } else if (length(DiagnosticDims) == 3) {
      if (!is.null(DiagnosticNames[[3]]) && "divergent__" %in% DiagnosticNames[[3]]) {
        DivergentCount <- sum(SamplerDiagnostics[, , "divergent__"], na.rm = TRUE)
      }
    } else if (length(DiagnosticDims) == 2) {
      if (!is.null(colnames(SamplerDiagnostics)) && "divergent__" %in% colnames(SamplerDiagnostics)) {
        DivergentCount <- sum(SamplerDiagnostics[, "divergent__"], na.rm = TRUE)
      }
    }
  }
  
  if (is.na(DivergentCount)) {
    DiagnosticSummary <- FitObject$diagnostic_summary()
    
    if (!is.null(DiagnosticSummary) && "num_divergent" %in% names(DiagnosticSummary)) {
      DivergentCount <- sum(DiagnosticSummary$num_divergent, na.rm = TRUE)
    } else if (!is.null(DiagnosticSummary) && "divergent__" %in% names(DiagnosticSummary)) {
      DivergentCount <- sum(DiagnosticSummary$divergent__, na.rm = TRUE)
    } else {
      DivergentCount <- NA_integer_
    }
  }
  
  SummaryTable <- FitObject$summary()
  
  data.frame(
    Scenario = ScenarioName,
    Simulation = SimulationId,
    Model = ModelName,
    MaxRhat = max(SummaryTable$rhat, na.rm = TRUE),
    MinBulkEss = min(SummaryTable$ess_bulk, na.rm = TRUE),
    MinTailEss = min(SummaryTable$ess_tail, na.rm = TRUE),
    DivergentCount = DivergentCount
  )
}

SummariseStudy1VectorRecovery <- function(RecoveryTable) {
  if (nrow(RecoveryTable) == 0) {
    return(data.frame())
  }
  
  RecoveryTable %>%
    group_by(Scenario, Parameter, Index) %>%
    summarise(
      TrueValue = mean(TrueValue),
      MeanEstimate = mean(PosteriorMean),
      MeanBias = mean(Bias),
      EmpiricalSd = SafeSd(PosteriorMean),
      Rmse = sqrt(mean(Bias^2)),
      MeanPosteriorSd = mean(PosteriorSd),
      Coverage95 = mean(Covered95),
      MeanRhat = SafeMean(Rhat),
      MaxRhat = SafeMax(Rhat),
      .groups = "drop"
    )
}

SummariseStudy1SigmaRecovery <- function(SigmaRecovery) {
  if (nrow(SigmaRecovery) == 0) {
    return(data.frame())
  }
  
  SigmaRecovery %>%
    group_by(Scenario) %>%
    summarise(
      MeanFrobeniusError = mean(FrobeniusError, na.rm = TRUE),
      MeanDiagonalBias = mean(MeanDiagonalBias, na.rm = TRUE),
      MeanMaxAbsoluteSigmaError = mean(MaxAbsoluteSigmaError, na.rm = TRUE),
      .groups = "drop"
    )
}

SummariseStudy1BoundaryRecovery <- function(BoundaryTable) {
  if (nrow(BoundaryTable) == 0) {
    return(data.frame())
  }
  
  BoundaryTable %>%
    group_by(Scenario, Treatment, Visit) %>%
    summarise(
      TrueLowerProb = mean(TrueLowerProb),
      MeanEstimatedLowerProb = mean(MeanEstimatedLowerProb),
      MeanLowerBias = mean(LowerBias),
      CoverageLower95 = mean(CoveredLower95),
      TrueUpperProb = mean(TrueUpperProb),
      MeanEstimatedUpperProb = mean(MeanEstimatedUpperProb),
      MeanUpperBias = mean(UpperBias),
      CoverageUpper95 = mean(CoveredUpper95),
      .groups = "drop"
    )
}

SummariseStudy2TargetRecovery <- function(RecoveryTable, GroupVars) {
  if (nrow(RecoveryTable) == 0) {
    return(data.frame())
  }
  
  RecoveryTable %>%
    group_by(across(all_of(GroupVars))) %>%
    summarise(
      TrueValue = mean(TrueValue),
      MeanEstimate = mean(PosteriorMean),
      MeanBias = mean(Bias),
      EmpiricalSd = SafeSd(PosteriorMean),
      Rmse = sqrt(mean(Bias^2)),
      MeanPosteriorSd = mean(PosteriorSd),
      Coverage95 = mean(Covered95),
      .groups = "drop"
    )
}

SummariseStudy2BoundaryRecovery <- function(BoundaryTable) {
  if (nrow(BoundaryTable) == 0) {
    return(data.frame())
  }
  
  BoundaryTable %>%
    group_by(Scenario, Model, Treatment, Visit) %>%
    summarise(
      TrueLowerProb = mean(TrueLowerProb),
      MeanEstimatedLowerProb = mean(MeanEstimatedLowerProb),
      MeanLowerBias = mean(LowerBias),
      CoverageLower95 = mean(CoveredLower95),
      TrueUpperProb = mean(TrueUpperProb),
      MeanEstimatedUpperProb = mean(MeanEstimatedUpperProb),
      MeanUpperBias = mean(UpperBias),
      CoverageUpper95 = mean(CoveredUpper95),
      .groups = "drop"
    )
}

SummariseStudy2SupportViolations <- function(SupportTable) {
  if (nrow(SupportTable) == 0) {
    return(data.frame())
  }
  
  SupportTable %>%
    group_by(Scenario, Model, Treatment, Visit) %>%
    summarise(
      MeanLowerViolationProb = mean(MeanLowerViolationProb),
      MeanUpperViolationProb = mean(MeanUpperViolationProb),
      .groups = "drop"
    )
}

SummariseMissingness <- function(MissingnessSummary) {
  if (nrow(MissingnessSummary) == 0) {
    return(data.frame())
  }
  
  MissingnessSummary %>%
    group_by(Scenario, Simulation, Visit) %>%
    summarise(
      MissingCount = mean(MissingCount),
      MissingProportion = mean(MissingProportion),
      .groups = "drop"
    ) %>%
    group_by(Scenario, Visit) %>%
    summarise(
      MeanMissingCount = mean(MissingCount),
      MeanMissingProportion = mean(MissingProportion),
      .groups = "drop"
    )
}

BindTaskElement <- function(ResultList, ElementName) {
  ElementList <- lapply(
    ResultList,
    function(X) {
      X[[ElementName]]
    }
  )
  
  ElementList <- Filter(
    function(X) {
      !is.null(X) && nrow(X) > 0
    },
    ElementList
  )
  
  if (length(ElementList) == 0) {
    return(data.frame())
  }
  
  bind_rows(ElementList)
}

ValidateScenarioList <- function(ScenarioList, TVisits) {
  if (length(ScenarioList) == 0) {
    stop("ScenarioList must contain at least one scenario.")
  }
  
  ScenarioNames <- vapply(ScenarioList, function(X) X$Name, character(1))
  
  if (anyDuplicated(ScenarioNames) > 0) {
    stop("Scenario names must be unique.")
  }
  
  for (IScenario in seq_along(ScenarioList)) {
    ScenarioDefinition <- ScenarioList[[IScenario]]
    
    if (length(ScenarioDefinition$ControlLowerProb) != TVisits) {
      stop("ControlLowerProb must have length TVisits for every scenario.")
    }
    
    if (length(ScenarioDefinition$ControlUpperProb) != TVisits) {
      stop("ControlUpperProb must have length TVisits for every scenario.")
    }
    
    if (length(ScenarioDefinition$StandardizedShift) != TVisits) {
      stop("StandardizedShift must have length TVisits for every scenario.")
    }
    
    if (length(ScenarioDefinition$DropoutHazardByVisit) != TVisits) {
      stop("DropoutHazardByVisit must have length TVisits for every scenario.")
    }
  }
}

CreateScenarioObjects <- function(ScenarioList, LowerThreshold, UpperThreshold, LowerBound, UpperBound) {
  OutputList <- vector("list", length(ScenarioList))
  
  for (IScenario in seq_along(ScenarioList)) {
    ScenarioDefinition <- ScenarioList[[IScenario]]
    
    ScenarioObject <- CreateScenarioFromProbabilities(
      ControlLowerProb = ScenarioDefinition$ControlLowerProb,
      ControlUpperProb = ScenarioDefinition$ControlUpperProb,
      StandardizedShift = ScenarioDefinition$StandardizedShift,
      Rho = ScenarioDefinition$Rho,
      LowerThreshold = LowerThreshold,
      UpperThreshold = UpperThreshold
    )
    
    ScenarioObject$ObservedTruth <- ComputeScenarioTruthObservedScale(
      ScenarioObject = ScenarioObject,
      LowerBound = LowerBound,
      UpperBound = UpperBound,
      LowerThreshold = LowerThreshold,
      UpperThreshold = UpperThreshold
    )
    ScenarioObject$Name <- ScenarioDefinition$Name
    ScenarioObject$DropoutHazardByVisit <- ScenarioDefinition$DropoutHazardByVisit
    ScenarioObject$Rho <- ScenarioDefinition$Rho
    ScenarioObject$ControlLowerProb <- ScenarioDefinition$ControlLowerProb
    ScenarioObject$ControlUpperProb <- ScenarioDefinition$ControlUpperProb
    ScenarioObject$StandardizedShift <- ScenarioDefinition$StandardizedShift
    OutputList[[IScenario]] <- ScenarioObject
  }
  
  OutputList
}

BuildScenarioDefinitionTable <- function(ScenarioObjects, TVisits) {
  bind_rows(
    lapply(
      ScenarioObjects,
      function(ScenarioObject) {
        data.frame(
          Scenario = ScenarioObject$Name,
          Visit = seq_len(TVisits),
          ControlLowerProb = ScenarioObject$ControlLowerProb,
          ControlUpperProb = ScenarioObject$ControlUpperProb,
          StandardizedShift = ScenarioObject$StandardizedShift,
          DropoutHazard = ScenarioObject$DropoutHazardByVisit,
          Rho = ScenarioObject$Rho
        )
      }
    )
  )
}

WriteScenarioTruthOutputs <- function(ScenarioObjects, OutputDir) {
  for (ScenarioObject in ScenarioObjects) {
    ScenarioDir <- file.path(OutputDir, ScenarioObject$Name)
    dir.create(ScenarioDir, recursive = TRUE, showWarnings = FALSE)
    
    TruthParameterTable <- data.frame(
      Scenario = ScenarioObject$Name,
      Visit = seq_len(length(ScenarioObject$Alpha)),
      AlphaTrue = ScenarioObject$Alpha,
      DeltaTrue = ScenarioObject$Delta,
      SigmaSdTrue = sqrt(diag(ScenarioObject$Sigma)),
      StandardizedShift = ScenarioObject$StandardizedShift
    )
    
    DropoutDesign <- data.frame(
      Scenario = ScenarioObject$Name,
      Visit = seq_len(length(ScenarioObject$DropoutHazardByVisit)),
      DropoutHazard = ScenarioObject$DropoutHazardByVisit
    )
    
    write.csv(TruthParameterTable, file = file.path(ScenarioDir, "TruthParameters.csv"), row.names = FALSE)
    write.csv(ScenarioObject$Sigma, file = file.path(ScenarioDir, "TruthSigma.csv"), row.names = FALSE)
    write.csv(ScenarioObject$BoundaryTruth, file = file.path(ScenarioDir, "TruthBoundaryProbabilities.csv"), row.names = FALSE)
    write.csv(ScenarioObject$ObservedTruth$MeanTruthTable, file = file.path(ScenarioDir, "TruthObservedMeans.csv"), row.names = FALSE)
    write.csv(ScenarioObject$ObservedTruth$ContrastTruthTable, file = file.path(ScenarioDir, "TruthObservedContrasts.csv"), row.names = FALSE)
    write.csv(ScenarioObject$ScenarioCheck, file = file.path(ScenarioDir, "ScenarioCheck.csv"), row.names = FALSE)
    write.csv(DropoutDesign, file = file.path(ScenarioDir, "DropoutDesign.csv"), row.names = FALSE)
  }
}

CollapseInputVector <- function(X, Digits = 12) {
  if (length(X) == 0) {
    return("")
  }
  
  if (is.numeric(X)) {
    Formatted <- format(signif(X, Digits), scientific = FALSE, trim = TRUE)
  } else if (is.logical(X)) {
    Formatted <- ifelse(X, "TRUE", "FALSE")
  } else {
    Formatted <- as.character(X)
  }
  
  paste(Formatted, collapse = "|")
}

ValidateInputConfigList <- function(InputConfigList) {
  if (length(InputConfigList) == 0) {
    stop("InputConfigList must contain at least one input configuration.")
  }
  
  InputIdVec <- vapply(InputConfigList, function(X) X$InputId, character(1))
  
  if (anyDuplicated(InputIdVec) > 0) {
    stop("InputId values must be unique.")
  }
  
  RequiredFields <- c(
    "InputId",
    "ScenarioSet",
    "NSubjects",
    "TVisits",
    "ScoreStep",
    "LowerBound",
    "UpperBound",
    "NSimPerScenario",
    "Warmup",
    "Sampling",
    "ChainsPerFit",
    "MaxCoreFraction",
    "AdaptDelta",
    "MaxTreedepth",
    "ForceRecompile",
    "UseParallel",
    "HermiteNodes",
    "ModelNames",
    "ScenarioList"
  )
  
  for (IConfig in seq_along(InputConfigList)) {
    MissingFields <- setdiff(RequiredFields, names(InputConfigList[[IConfig]]))
    
    if (length(MissingFields) > 0) {
      stop(
        "InputConfigList[[", IConfig, "]] is missing required fields: ",
        paste(MissingFields, collapse = ", ")
      )
    }
    
    ValidateScenarioList(
      ScenarioList = InputConfigList[[IConfig]]$ScenarioList,
      TVisits = InputConfigList[[IConfig]]$TVisits
    )
  }
}

BuildInputObject <- function(InputConfig, MasterOutputDir, MasterCmdStanOutputDir) {
  ContinuityCorrection <- InputConfig$ScoreStep / 2
  ScaleWidth <- InputConfig$UpperBound - InputConfig$LowerBound + InputConfig$ScoreStep
  LowerThreshold <- qnorm(ContinuityCorrection / ScaleWidth)
  UpperThreshold <- qnorm((ScaleWidth - ContinuityCorrection) / ScaleWidth)
  HermiteRule <- BuildGaussHermiteRule(NNodes = InputConfig$HermiteNodes)
  
  ScenarioObjects <- CreateScenarioObjects(
    ScenarioList = InputConfig$ScenarioList,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold,
    LowerBound = InputConfig$LowerBound,
    UpperBound = InputConfig$UpperBound
  )
  
  InputOutputDir <- file.path(MasterOutputDir, InputConfig$InputId)
  InputCmdStanOutputDir <- file.path(MasterCmdStanOutputDir, InputConfig$InputId)
  dir.create(InputOutputDir, recursive = TRUE, showWarnings = FALSE)
  dir.create(InputCmdStanOutputDir, recursive = TRUE, showWarnings = FALSE)
  
  SettingsList <- list(
    InputId = InputConfig$InputId,
    ScenarioSet = InputConfig$ScenarioSet,
    NSubjects = InputConfig$NSubjects,
    TVisits = InputConfig$TVisits,
    ScoreStep = InputConfig$ScoreStep,
    LowerBound = InputConfig$LowerBound,
    UpperBound = InputConfig$UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold,
    NSimPerScenario = InputConfig$NSimPerScenario,
    ChainsPerFit = InputConfig$ChainsPerFit,
    ParallelChainsPerFit = InputConfig$ChainsPerFit,
    Warmup = InputConfig$Warmup,
    Sampling = InputConfig$Sampling,
    AdaptDelta = InputConfig$AdaptDelta,
    MaxTreedepth = InputConfig$MaxTreedepth,
    CmdStanOutputDir = InputCmdStanOutputDir,
    ModelNames = InputConfig$ModelNames
  )
  
  InputMetadata <- data.frame(
    InputId = InputConfig$InputId,
    ScenarioSet = InputConfig$ScenarioSet,
    NSubjects = InputConfig$NSubjects,
    TVisits = InputConfig$TVisits,
    ScoreStep = InputConfig$ScoreStep,
    LowerBound = InputConfig$LowerBound,
    UpperBound = InputConfig$UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold,
    NSimPerScenario = InputConfig$NSimPerScenario,
    Warmup = InputConfig$Warmup,
    Sampling = InputConfig$Sampling,
    ChainsPerFit = InputConfig$ChainsPerFit,
    MaxCoreFraction = InputConfig$MaxCoreFraction,
    AdaptDelta = InputConfig$AdaptDelta,
    MaxTreedepth = InputConfig$MaxTreedepth,
    ForceRecompile = InputConfig$ForceRecompile,
    UseParallel = InputConfig$UseParallel,
    HermiteNodes = InputConfig$HermiteNodes,
    ModelNames = CollapseInputVector(InputConfig$ModelNames),
    stringsAsFactors = FALSE
  )
  
  ScenarioMetadata <- bind_rows(
    lapply(
      ScenarioObjects,
      function(ScenarioObject) {
        data.frame(
          InputId = InputConfig$InputId,
          ScenarioSet = InputConfig$ScenarioSet,
          Scenario = ScenarioObject$Name,
          ControlLowerProb = CollapseInputVector(ScenarioObject$ControlLowerProb),
          ControlUpperProb = CollapseInputVector(ScenarioObject$ControlUpperProb),
          StandardizedShift = CollapseInputVector(ScenarioObject$StandardizedShift),
          DropoutHazardByVisit = CollapseInputVector(ScenarioObject$DropoutHazardByVisit),
          Rho = ScenarioObject$Rho,
          stringsAsFactors = FALSE
        )
      }
    )
  )
  
  list(
    InputId = InputConfig$InputId,
    ScenarioSet = InputConfig$ScenarioSet,
    UseParallel = InputConfig$UseParallel,
    ForceRecompile = InputConfig$ForceRecompile,
    HermiteRule = HermiteRule,
    InputOutputDir = InputOutputDir,
    ScenarioObjects = ScenarioObjects,
    SettingsList = SettingsList,
    InputMetadata = InputMetadata,
    ScenarioMetadata = ScenarioMetadata
  )
}

BuildInputObjectList <- function(InputConfigList, MasterOutputDir, MasterCmdStanOutputDir) {
  lapply(
    InputConfigList,
    function(InputConfig) {
      BuildInputObject(
        InputConfig = InputConfig,
        MasterOutputDir = MasterOutputDir,
        MasterCmdStanOutputDir = MasterCmdStanOutputDir
      )
    }
  )
}

BuildInputConfigTable <- function(InputObjectList) {
  bind_rows(lapply(InputObjectList, function(X) X$InputMetadata))
}

BuildScenarioInputTable <- function(InputObjectList) {
  bind_rows(lapply(InputObjectList, function(X) X$ScenarioMetadata))
}

BuildGlobalCorePlan <- function(InputObjectList) {
  MaxCoreFraction <- max(vapply(InputObjectList, function(X) X$InputMetadata$MaxCoreFraction[1], numeric(1)))
  MaxChainsPerFit <- max(vapply(InputObjectList, function(X) X$InputMetadata$ChainsPerFit[1], numeric(1)))
  
  BuildCorePlan(
    MaxCoreFraction = MaxCoreFraction,
    ChainsPerFit = MaxChainsPerFit
  )
}

BuildTaskTable <- function(InputObjectList) {
  bind_rows(
    lapply(
      seq_along(InputObjectList),
      function(InputIndex) {
        InputObject <- InputObjectList[[InputIndex]]
        
        TaskTable <- expand.grid(
          InputIndex = InputIndex,
          ScenarioIndex = seq_along(InputObject$ScenarioObjects),
          SimulationId = seq_len(InputObject$SettingsList$NSimPerScenario),
          KEEP.OUT.ATTRS = FALSE,
          stringsAsFactors = FALSE
        )
        
        TaskTable$InputId <- InputObject$InputId
        TaskTable$ScenarioSet <- InputObject$ScenarioSet
        TaskTable$Scenario <- vapply(
          TaskTable$ScenarioIndex,
          function(I) {
            InputObject$ScenarioObjects[[I]]$Name
          },
          character(1)
        )
        
        TaskTable
      }
    )
  )
}

BuildTaskMetadata <- function(InputObject, ScenarioObject, SimulationId, TaskOutputDir, Treatment, LowerObserved, UpperObserved) {
  data.frame(
    InputId = InputObject$InputId,
    ScenarioSet = InputObject$ScenarioSet,
    Scenario = ScenarioObject$Name,
    Simulation = SimulationId,
    TaskOutputDir = normalizePath(TaskOutputDir, winslash = "/", mustWork = FALSE),
    ControlCount = sum(Treatment == 0),
    TreatmentCount = sum(Treatment == 1),
    LowerObserved = LowerObserved,
    UpperObserved = UpperObserved,
    NSubjects = InputObject$SettingsList$NSubjects,
    TVisits = InputObject$SettingsList$TVisits,
    ScoreStep = InputObject$SettingsList$ScoreStep,
    LowerBound = InputObject$SettingsList$LowerBound,
    UpperBound = InputObject$SettingsList$UpperBound,
    LowerThreshold = InputObject$SettingsList$LowerThreshold,
    UpperThreshold = InputObject$SettingsList$UpperThreshold,
    NSimPerScenario = InputObject$SettingsList$NSimPerScenario,
    Warmup = InputObject$SettingsList$Warmup,
    Sampling = InputObject$SettingsList$Sampling,
    ChainsPerFit = InputObject$SettingsList$ChainsPerFit,
    AdaptDelta = InputObject$SettingsList$AdaptDelta,
    MaxTreedepth = InputObject$SettingsList$MaxTreedepth,
    ModelNames = CollapseInputVector(InputObject$SettingsList$ModelNames),
    ControlLowerProb = CollapseInputVector(ScenarioObject$ControlLowerProb),
    ControlUpperProb = CollapseInputVector(ScenarioObject$ControlUpperProb),
    StandardizedShift = CollapseInputVector(ScenarioObject$StandardizedShift),
    DropoutHazardByVisit = CollapseInputVector(ScenarioObject$DropoutHazardByVisit),
    Rho = ScenarioObject$Rho,
    stringsAsFactors = FALSE
  )
}

AttachTaskMetadata <- function(DataFrame, TaskMetadata) {
  if (is.null(DataFrame) || nrow(DataFrame) == 0) {
    return(DataFrame)
  }
  
  ExtraNames <- setdiff(names(TaskMetadata), names(DataFrame))
  
  cbind(
    TaskMetadata[rep(1, nrow(DataFrame)), ExtraNames, drop = FALSE],
    DataFrame
  )
}

PrepareStanModelFiles <- function(ModelName, ModelCode, ForceRecompile = FALSE, Quiet = TRUE) {
  StanFile <- write_stan_file(
    code = ModelCode,
    dir = getOption("cmdstanr_write_stan_file_dir")
  )
  
  ModelObject <- cmdstan_model(
    stan_file = StanFile,
    compile = TRUE,
    force_recompile = ForceRecompile,
    quiet = Quiet
  )
  
  list(
    ModelName = ModelName,
    StanFile = ModelObject$stan_file(),
    ExeFile = ModelObject$exe_file()
  )
}

BuildCorePlan <- function(MaxCoreFraction, ChainsPerFit) {
  DetectedCores <- parallel::detectCores(logical = TRUE)
  
  if (!is.finite(DetectedCores) || DetectedCores < ChainsPerFit) {
    stop("At least two detected cores are required to run two parallel chains per fit.")
  }
  
  if (MaxCoreFraction <= 0 || MaxCoreFraction > 1) {
    stop("MaxCoreFraction must lie in (0, 1].")
  }
  
  TotalCoreBudget <- floor(DetectedCores * MaxCoreFraction)
  TotalCoreBudget <- max(ChainsPerFit, TotalCoreBudget)
  TotalCoreBudget <- min(DetectedCores, TotalCoreBudget)
  
  WorkerCount <- max(1L, floor(TotalCoreBudget / ChainsPerFit))
  
  list(
    DetectedCores = DetectedCores,
    ChainsPerFit = ChainsPerFit,
    ParallelChainsPerFit = ChainsPerFit,
    TotalCoreBudget = TotalCoreBudget,
    WorkerCount = WorkerCount
  )
}

CreateModelSimulationSummary <- function(SimulationStatus, FitDiagnostics) {
  if (nrow(SimulationStatus) == 0) {
    return(data.frame())
  }
  
  StatusSummary <- SimulationStatus %>%
    group_by(InputId, ScenarioSet, Scenario, Model) %>%
    summarise(
      NSim = n(),
      NSuccess = sum(Success),
      FailureCount = sum(!Success),
      MeanControlCount = SafeMean(ControlCount[Success]),
      MeanTreatmentCount = SafeMean(TreatmentCount[Success]),
      MeanLowerObserved = SafeMean(LowerObserved[Success]),
      MeanUpperObserved = SafeMean(UpperObserved[Success]),
      .groups = "drop"
    )
  
  if (nrow(FitDiagnostics) == 0) {
    StatusSummary$MeanMaxRhat <- NA_real_
    StatusSummary$MaxMaxRhat <- NA_real_
    StatusSummary$MeanMinBulkEss <- NA_real_
    StatusSummary$MeanMinTailEss <- NA_real_
    StatusSummary$MeanDivergentCount <- NA_real_
    StatusSummary$MaxDivergentCount <- NA_real_
    return(ApplyCanonicalOrdering(StatusSummary))
  }
  
  FitSummary <- FitDiagnostics %>%
    group_by(InputId, ScenarioSet, Scenario, Model) %>%
    summarise(
      MeanMaxRhat = SafeMean(MaxRhat),
      MaxMaxRhat = SafeMax(MaxRhat),
      MeanMinBulkEss = SafeMean(MinBulkEss),
      MeanMinTailEss = SafeMean(MinTailEss),
      MeanDivergentCount = SafeMean(DivergentCount),
      MaxDivergentCount = SafeMax(DivergentCount),
      .groups = "drop"
    )
  
  OutputTable <- left_join(
    StatusSummary,
    FitSummary,
    by = c("InputId", "ScenarioSet", "Scenario", "Model")
  )
  
  ApplyCanonicalOrdering(OutputTable)
}

SummariseStudy1VectorRecovery <- function(RecoveryTable) {
  if (nrow(RecoveryTable) == 0) {
    return(data.frame())
  }
  
  RecoveryTable %>%
    group_by(InputId, ScenarioSet, Scenario, Parameter, Index) %>%
    summarise(
      TrueValue = mean(TrueValue),
      MeanEstimate = mean(PosteriorMean),
      MeanBias = mean(Bias),
      EmpiricalSd = SafeSd(PosteriorMean),
      Rmse = sqrt(mean(Bias^2)),
      MeanPosteriorSd = mean(PosteriorSd),
      Coverage95 = mean(Covered95),
      MeanRhat = SafeMean(Rhat),
      MaxRhat = SafeMax(Rhat),
      .groups = "drop"
    )
}

SummariseStudy1SigmaRecovery <- function(SigmaRecovery) {
  if (nrow(SigmaRecovery) == 0) {
    return(data.frame())
  }
  
  SigmaRecovery %>%
    group_by(InputId, ScenarioSet, Scenario) %>%
    summarise(
      MeanFrobeniusError = mean(FrobeniusError, na.rm = TRUE),
      MeanDiagonalBias = mean(MeanDiagonalBias, na.rm = TRUE),
      MeanMaxAbsoluteSigmaError = mean(MaxAbsoluteSigmaError, na.rm = TRUE),
      .groups = "drop"
    )
}

SummariseStudy1BoundaryRecovery <- function(BoundaryTable) {
  if (nrow(BoundaryTable) == 0) {
    return(data.frame())
  }
  
  BoundaryTable %>%
    group_by(InputId, ScenarioSet, Scenario, Treatment, Visit) %>%
    summarise(
      TrueLowerProb = mean(TrueLowerProb),
      MeanEstimatedLowerProb = mean(MeanEstimatedLowerProb),
      MeanLowerBias = mean(LowerBias),
      CoverageLower95 = mean(CoveredLower95),
      TrueUpperProb = mean(TrueUpperProb),
      MeanEstimatedUpperProb = mean(MeanEstimatedUpperProb),
      MeanUpperBias = mean(UpperBias),
      CoverageUpper95 = mean(CoveredUpper95),
      .groups = "drop"
    )
}

SummariseStudy2BoundaryRecovery <- function(BoundaryTable) {
  if (nrow(BoundaryTable) == 0) {
    return(data.frame())
  }
  
  BoundaryTable %>%
    group_by(InputId, ScenarioSet, Scenario, Model, Treatment, Visit) %>%
    summarise(
      TrueLowerProb = mean(TrueLowerProb),
      MeanEstimatedLowerProb = mean(MeanEstimatedLowerProb),
      MeanLowerBias = mean(LowerBias),
      CoverageLower95 = mean(CoveredLower95),
      TrueUpperProb = mean(TrueUpperProb),
      MeanEstimatedUpperProb = mean(MeanEstimatedUpperProb),
      MeanUpperBias = mean(UpperBias),
      CoverageUpper95 = mean(CoveredUpper95),
      .groups = "drop"
    )
}

SummariseStudy2SupportViolations <- function(SupportTable) {
  if (nrow(SupportTable) == 0) {
    return(data.frame())
  }
  
  SupportTable %>%
    group_by(InputId, ScenarioSet, Scenario, Model, Treatment, Visit) %>%
    summarise(
      MeanLowerViolationProb = mean(MeanLowerViolationProb),
      MeanUpperViolationProb = mean(MeanUpperViolationProb),
      .groups = "drop"
    )
}

SummariseMissingness <- function(MissingnessSummary) {
  if (nrow(MissingnessSummary) == 0) {
    return(data.frame())
  }
  
  MissingnessSummary %>%
    group_by(InputId, ScenarioSet, Scenario, Simulation, Visit) %>%
    summarise(
      MissingCount = mean(MissingCount),
      MissingProportion = mean(MissingProportion),
      .groups = "drop"
    ) %>%
    group_by(InputId, ScenarioSet, Scenario, Visit) %>%
    summarise(
      MeanMissingCount = mean(MissingCount),
      MeanMissingProportion = mean(MissingProportion),
      .groups = "drop"
    )
}

CleanupModelOutputDir <- function(ModelOutputDir, KeepCmdStanFiles, KeepFailedCmdStanFiles, Success) {
  if (isTRUE(KeepCmdStanFiles)) {
    return(invisible(NULL))
  }
  
  if (!isTRUE(Success) && isTRUE(KeepFailedCmdStanFiles)) {
    return(invisible(NULL))
  }
  
  if (!is.null(ModelOutputDir) && dir.exists(ModelOutputDir)) {
    unlink(ModelOutputDir, recursive = TRUE, force = TRUE)
  }
  
  invisible(NULL)
}

CleanupTaskOutputDir <- function(TaskOutputDir, KeepCmdStanFiles) {
  if (isTRUE(KeepCmdStanFiles)) {
    return(invisible(NULL))
  }
  
  if (!is.null(TaskOutputDir) && dir.exists(TaskOutputDir)) {
    RemainingFiles <- list.files(TaskOutputDir, all.files = TRUE, no.. = TRUE, recursive = TRUE)
    
    if (length(RemainingFiles) == 0) {
      unlink(TaskOutputDir, recursive = TRUE, force = TRUE)
    }
  }
  
  invisible(NULL)
}

MixedBoundaryLongitudinal <- '
data {
    int<lower=1> NSubjects;
    int<lower=1> TVisits;
    int<lower=1> MaxObs;
    array[NSubjects] int<lower=0, upper=1> Treatment;
    array[NSubjects] int<lower=0, upper=MaxObs> NObs;
    array[NSubjects, MaxObs] int<lower=1, upper=TVisits> ObsIndex;
    array[NSubjects, MaxObs] int<lower=0, upper=3> ObsTypePad;
    matrix[NSubjects, MaxObs] HInteriorPad;
    array[NSubjects, MaxObs] int<lower=0> LowerIndexPad;
    array[NSubjects, MaxObs] int<lower=0> UpperIndexPad;
    int<lower=0> TotalLowerObserved;
    int<lower=0> TotalUpperObserved;
    int<lower=1> TotalLowerObservedStan;
    int<lower=1> TotalUpperObservedStan;
    real LowerThreshold;
    real UpperThreshold;
}
parameters {
    vector[TVisits] Alpha;
    vector[TVisits] Delta;
    vector<lower=0>[TVisits] SigmaScale;
    cholesky_factor_corr[TVisits] LCorr;
    vector<upper=LowerThreshold>[TotalLowerObservedStan] HLower;
    vector<lower=UpperThreshold>[TotalUpperObservedStan] HUpper;
}
transformed parameters {
    matrix[TVisits, TVisits] LSigma;
    matrix[TVisits, TVisits] Sigma;

    LSigma = diag_pre_multiply(SigmaScale, LCorr);
    Sigma = multiply_lower_tri_self_transpose(LSigma);
}
model {
    Alpha ~ normal(0, 100);
    Delta ~ normal(0, 100);
    SigmaScale ~ student_t(3, 0, 10);
    LCorr ~ lkj_corr_cholesky(1);

    if (TotalLowerObserved == 0) {
        HLower[1] ~ normal(LowerThreshold - 1, 1);
    }

    if (TotalUpperObserved == 0) {
        HUpper[1] ~ normal(UpperThreshold + 1, 1);
    }

    for (ISubj in 1:NSubjects) {
        int NThis;
        vector[TVisits] MuFull;
        vector[MaxObs] HThisPad;
        vector[MaxObs] MuObsPad;
        matrix[MaxObs, MaxObs] SigmaObsPad;

        NThis = NObs[ISubj];
        MuFull = Alpha + Treatment[ISubj] * Delta;

        for (J in 1:MaxObs) {
            HThisPad[J] = 0;
            MuObsPad[J] = 0;
            for (K in 1:MaxObs) {
                SigmaObsPad[J, K] = 0;
            }
        }

        if (NThis > 0) {
            for (J in 1:NThis) {
                if (ObsTypePad[ISubj, J] == 1) {
                    HThisPad[J] = HLower[LowerIndexPad[ISubj, J]];
                } else if (ObsTypePad[ISubj, J] == 2) {
                    HThisPad[J] = HInteriorPad[ISubj, J];
                } else if (ObsTypePad[ISubj, J] == 3) {
                    HThisPad[J] = HUpper[UpperIndexPad[ISubj, J]];
                }

                MuObsPad[J] = MuFull[ObsIndex[ISubj, J]];
            }

            for (J in 1:NThis) {
                for (K in 1:NThis) {
                    SigmaObsPad[J, K] = Sigma[ObsIndex[ISubj, J], ObsIndex[ISubj, K]];
                }
            }

            target += multi_normal_lpdf(
                segment(HThisPad, 1, NThis) |
                segment(MuObsPad, 1, NThis),
                block(SigmaObsPad, 1, 1, NThis, NThis)
            );
        }
    }
}
'

GenericObservedGaussianLongitudinal <- '
data {
    int<lower=1> NSubjects;
    int<lower=1> TVisits;
    int<lower=1> MaxObs;
    array[NSubjects] int<lower=0, upper=1> Treatment;
    array[NSubjects] int<lower=0, upper=MaxObs> NObs;
    array[NSubjects, MaxObs] int<lower=1, upper=TVisits> ObsIndex;
    matrix[NSubjects, MaxObs] ObsValuePad;
}
parameters {
    vector[TVisits] Alpha;
    vector[TVisits] Delta;
    vector<lower=0>[TVisits] SigmaScale;
    cholesky_factor_corr[TVisits] LCorr;
}
transformed parameters {
    matrix[TVisits, TVisits] LSigma;
    matrix[TVisits, TVisits] Sigma;

    LSigma = diag_pre_multiply(SigmaScale, LCorr);
    Sigma = multiply_lower_tri_self_transpose(LSigma);
}
model {
    Alpha ~ normal(0, 100);
    Delta ~ normal(0, 100);
    SigmaScale ~ student_t(3, 0, 10);
    LCorr ~ lkj_corr_cholesky(1);

    for (ISubj in 1:NSubjects) {
        int NThis;
        vector[TVisits] MuFull;
        vector[MaxObs] YThisPad;
        vector[MaxObs] MuObsPad;
        matrix[MaxObs, MaxObs] SigmaObsPad;

        NThis = NObs[ISubj];
        MuFull = Alpha + Treatment[ISubj] * Delta;

        for (J in 1:MaxObs) {
            YThisPad[J] = 0;
            MuObsPad[J] = 0;
            for (K in 1:MaxObs) {
                SigmaObsPad[J, K] = 0;
            }
        }

        if (NThis > 0) {
            for (J in 1:NThis) {
                YThisPad[J] = ObsValuePad[ISubj, J];
                MuObsPad[J] = MuFull[ObsIndex[ISubj, J]];
            }

            for (J in 1:NThis) {
                for (K in 1:NThis) {
                    SigmaObsPad[J, K] = Sigma[ObsIndex[ISubj, J], ObsIndex[ISubj, K]];
                }
            }

            target += multi_normal_lpdf(
                segment(YThisPad, 1, NThis) |
                segment(MuObsPad, 1, NThis),
                block(SigmaObsPad, 1, 1, NThis, NThis)
            );
        }
    }
}
'

# Integrated utilities -------------------------------------------------

ValidateSensitivityRuleList <- function(SensitivityRuleList) {
  if (length(SensitivityRuleList) == 0) {
    stop("SensitivityRuleList must contain at least one rule.")
  }
  
  AllowedRules <- c("MAR", "J2R", "CR", "WJ2R")
  RuleNames <- vapply(SensitivityRuleList, function(X) X$Name, character(1))
  
  if (anyDuplicated(RuleNames) > 0) {
    stop("Sensitivity-rule names must be unique.")
  }
  
  for (IRule in seq_along(SensitivityRuleList)) {
    RuleObject <- SensitivityRuleList[[IRule]]
    MissingFields <- setdiff(c("Name", "Rule"), names(RuleObject))
    
    if (length(MissingFields) > 0) {
      stop(
        "Sensitivity rule is missing required fields: ",
        paste(MissingFields, collapse = ", ")
      )
    }
    
    if (!(RuleObject$Rule %in% AllowedRules)) {
      stop(
        "Rule must be one of ",
        paste(AllowedRules, collapse = ", "),
        "."
      )
    }
    
    if (RuleObject$Rule == "WJ2R") {
      if (is.null(RuleObject$Omega) || !is.finite(RuleObject$Omega)) {
        stop("Omega must be supplied for WJ2R sensitivity rules.")
      }
      
      if (RuleObject$Omega < 0 || RuleObject$Omega > 1) {
        stop("Omega must lie in [0, 1].")
      }
    }
  }
}

CollapseSensitivityRuleList <- function(SensitivityRuleList) {
  if (length(SensitivityRuleList) == 0) {
    return("")
  }
  
  RuleLabels <- vapply(
    SensitivityRuleList,
    function(RuleObject) {
      if (identical(RuleObject$Rule, "WJ2R")) {
        paste0(RuleObject$Name, ":", RuleObject$Rule, ":", format(signif(RuleObject$Omega, 6), scientific = FALSE, trim = TRUE))
      } else {
        paste0(RuleObject$Name, ":", RuleObject$Rule)
      }
    },
    character(1)
  )
  
  paste(RuleLabels, collapse = "|")
}

ValidateRbmiScenarioList <- function(ScenarioList, TVisits) {
  if (length(ScenarioList) == 0) {
    stop("ScenarioList must contain at least one RBMI scenario.")
  }
  
  ScenarioNames <- vapply(ScenarioList, function(X) X$Name, character(1))
  
  if (anyDuplicated(ScenarioNames) > 0) {
    stop("RBMI scenario names must be unique.")
  }
  
  AllowedTruthRules <- c("MAR", "J2R", "CR", "WJ2R")
  
  for (IScenario in seq_along(ScenarioList)) {
    ScenarioDefinition <- ScenarioList[[IScenario]]
    
    RequiredFields <- c(
      "Name",
      "ControlLowerProb",
      "ControlUpperProb",
      "StandardizedShift",
      "Rho",
      "IntermittentMissingProbByVisit",
      "TailDropoutHazardByVisit",
      "TruthRule"
    )
    
    MissingFields <- setdiff(RequiredFields, names(ScenarioDefinition))
    
    if (length(MissingFields) > 0) {
      stop(
        "RBMI scenario is missing required fields: ",
        paste(MissingFields, collapse = ", ")
      )
    }
    
    if (length(ScenarioDefinition$ControlLowerProb) != TVisits) {
      stop("ControlLowerProb must have length TVisits for every RBMI scenario.")
    }
    
    if (length(ScenarioDefinition$ControlUpperProb) != TVisits) {
      stop("ControlUpperProb must have length TVisits for every RBMI scenario.")
    }
    
    if (length(ScenarioDefinition$StandardizedShift) != TVisits) {
      stop("StandardizedShift must have length TVisits for every RBMI scenario.")
    }
    
    if (length(ScenarioDefinition$IntermittentMissingProbByVisit) != TVisits) {
      stop("IntermittentMissingProbByVisit must have length TVisits for every RBMI scenario.")
    }
    
    if (length(ScenarioDefinition$TailDropoutHazardByVisit) != TVisits) {
      stop("TailDropoutHazardByVisit must have length TVisits for every RBMI scenario.")
    }
    
    if (!(ScenarioDefinition$TruthRule %in% AllowedTruthRules)) {
      stop(
        "TruthRule must be one of ",
        paste(AllowedTruthRules, collapse = ", "),
        "."
      )
    }
    
    if (ScenarioDefinition$TruthRule == "WJ2R") {
      if (is.null(ScenarioDefinition$TruthOmega) || !is.finite(ScenarioDefinition$TruthOmega)) {
        stop("TruthOmega must be supplied for WJ2R scenarios.")
      }
      
      if (ScenarioDefinition$TruthOmega < 0 || ScenarioDefinition$TruthOmega > 1) {
        stop("TruthOmega must lie in [0, 1].")
      }
    }
  }
}

ValidateUnifiedInputConfigList <- function(InputConfigList) {
  if (length(InputConfigList) == 0) {
    stop("InputConfigList must contain at least one input configuration.")
  }
  
  InputIdVec <- vapply(InputConfigList, function(X) X$InputId, character(1))
  
  if (anyDuplicated(InputIdVec) > 0) {
    stop("InputId values must be unique.")
  }
  
  BaseRequiredFields <- c(
    "InputId",
    "StudyKind",
    "ScenarioSet",
    "NSubjects",
    "TVisits",
    "ScoreStep",
    "LowerBound",
    "UpperBound",
    "NSimPerScenario",
    "Warmup",
    "Sampling",
    "ChainsPerFit",
    "MaxCoreFraction",
    "AdaptDelta",
    "MaxTreedepth",
    "ForceRecompile",
    "UseParallel",
    "HermiteNodes",
    "ModelNames",
    "ScenarioList"
  )
  
  for (IConfig in seq_along(InputConfigList)) {
    InputConfig <- InputConfigList[[IConfig]]
    MissingFields <- setdiff(BaseRequiredFields, names(InputConfig))
    
    if (length(MissingFields) > 0) {
      stop(
        "InputConfigList[[", IConfig, "]] is missing required fields: ",
        paste(MissingFields, collapse = ", ")
      )
    }
    
    if (!(InputConfig$StudyKind %in% c("PrimaryModel", "Rbmi"))) {
      stop("StudyKind must be either 'PrimaryModel' or 'Rbmi'.")
    }
    
    if (InputConfig$StudyKind == "PrimaryModel") {
      ValidateScenarioList(
        ScenarioList = InputConfig$ScenarioList,
        TVisits = InputConfig$TVisits
      )
    } else {
      if (!("SensitivityRuleList" %in% names(InputConfig))) {
        stop("SensitivityRuleList must be supplied for RBMI input configurations.")
      }
      
      ValidateRbmiScenarioList(
        ScenarioList = InputConfig$ScenarioList,
        TVisits = InputConfig$TVisits
      )
      ValidateSensitivityRuleList(InputConfig$SensitivityRuleList)
      
      if (!all(InputConfig$ModelNames %in% c("MixedBoundary"))) {
        stop("RBMI simulations currently support ModelNames = c('MixedBoundary') only.")
      }
    }
  }
}

CreateRbmiScenarioObjects <- function(ScenarioList, LowerThreshold, UpperThreshold, LowerBound, UpperBound) {
  OutputList <- vector("list", length(ScenarioList))
  
  for (IScenario in seq_along(ScenarioList)) {
    ScenarioDefinition <- ScenarioList[[IScenario]]
    
    ScenarioObject <- CreateScenarioFromProbabilities(
      ControlLowerProb = ScenarioDefinition$ControlLowerProb,
      ControlUpperProb = ScenarioDefinition$ControlUpperProb,
      StandardizedShift = ScenarioDefinition$StandardizedShift,
      Rho = ScenarioDefinition$Rho,
      LowerThreshold = LowerThreshold,
      UpperThreshold = UpperThreshold
    )
    
    ScenarioObject$Name <- ScenarioDefinition$Name
    ScenarioObject$IntermittentMissingProbByVisit <- ScenarioDefinition$IntermittentMissingProbByVisit
    ScenarioObject$TailDropoutHazardByVisit <- ScenarioDefinition$TailDropoutHazardByVisit
    ScenarioObject$TruthRule <- ScenarioDefinition$TruthRule
    ScenarioObject$TruthOmega <- if (is.null(ScenarioDefinition$TruthOmega)) NA_real_ else ScenarioDefinition$TruthOmega
    ScenarioObject$Rho <- ScenarioDefinition$Rho
    ScenarioObject$ControlLowerProb <- ScenarioDefinition$ControlLowerProb
    ScenarioObject$ControlUpperProb <- ScenarioDefinition$ControlUpperProb
    ScenarioObject$StandardizedShift <- ScenarioDefinition$StandardizedShift
    OutputList[[IScenario]] <- ScenarioObject
  }
  
  OutputList
}

BuildRbmiInputObject <- function(InputConfig, MasterOutputDir, MasterCmdStanOutputDir) {
  ContinuityCorrection <- InputConfig$ScoreStep / 2
  ScaleWidth <- InputConfig$UpperBound - InputConfig$LowerBound + InputConfig$ScoreStep
  LowerThreshold <- qnorm(ContinuityCorrection / ScaleWidth)
  UpperThreshold <- qnorm((ScaleWidth - ContinuityCorrection) / ScaleWidth)
  HermiteRule <- BuildGaussHermiteRule(NNodes = InputConfig$HermiteNodes)
  
  ScenarioObjects <- CreateRbmiScenarioObjects(
    ScenarioList = InputConfig$ScenarioList,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold,
    LowerBound = InputConfig$LowerBound,
    UpperBound = InputConfig$UpperBound
  )
  
  InputOutputDir <- file.path(MasterOutputDir, InputConfig$InputId)
  InputCmdStanOutputDir <- file.path(MasterCmdStanOutputDir, InputConfig$InputId)
  dir.create(InputOutputDir, recursive = TRUE, showWarnings = FALSE)
  dir.create(InputCmdStanOutputDir, recursive = TRUE, showWarnings = FALSE)
  
  SettingsList <- list(
    StudyKind = "Rbmi",
    InputId = InputConfig$InputId,
    ScenarioSet = InputConfig$ScenarioSet,
    NSubjects = InputConfig$NSubjects,
    TVisits = InputConfig$TVisits,
    ScoreStep = InputConfig$ScoreStep,
    LowerBound = InputConfig$LowerBound,
    UpperBound = InputConfig$UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold,
    NSimPerScenario = InputConfig$NSimPerScenario,
    ChainsPerFit = InputConfig$ChainsPerFit,
    ParallelChainsPerFit = InputConfig$ChainsPerFit,
    Warmup = InputConfig$Warmup,
    Sampling = InputConfig$Sampling,
    AdaptDelta = InputConfig$AdaptDelta,
    MaxTreedepth = InputConfig$MaxTreedepth,
    CmdStanOutputDir = InputCmdStanOutputDir,
    ModelNames = InputConfig$ModelNames,
    SensitivityRuleList = InputConfig$SensitivityRuleList
  )
  
  InputMetadata <- data.frame(
    StudyKind = "Rbmi",
    InputId = InputConfig$InputId,
    ScenarioSet = InputConfig$ScenarioSet,
    NSubjects = InputConfig$NSubjects,
    TVisits = InputConfig$TVisits,
    ScoreStep = InputConfig$ScoreStep,
    LowerBound = InputConfig$LowerBound,
    UpperBound = InputConfig$UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold,
    NSimPerScenario = InputConfig$NSimPerScenario,
    Warmup = InputConfig$Warmup,
    Sampling = InputConfig$Sampling,
    ChainsPerFit = InputConfig$ChainsPerFit,
    MaxCoreFraction = InputConfig$MaxCoreFraction,
    AdaptDelta = InputConfig$AdaptDelta,
    MaxTreedepth = InputConfig$MaxTreedepth,
    ForceRecompile = InputConfig$ForceRecompile,
    UseParallel = InputConfig$UseParallel,
    HermiteNodes = InputConfig$HermiteNodes,
    ModelNames = CollapseInputVector(InputConfig$ModelNames),
    SensitivityRules = CollapseSensitivityRuleList(InputConfig$SensitivityRuleList),
    stringsAsFactors = FALSE
  )
  
  ScenarioMetadata <- bind_rows(
    lapply(
      ScenarioObjects,
      function(ScenarioObject) {
        data.frame(
          StudyKind = "Rbmi",
          InputId = InputConfig$InputId,
          ScenarioSet = InputConfig$ScenarioSet,
          Scenario = ScenarioObject$Name,
          ControlLowerProb = CollapseInputVector(ScenarioObject$ControlLowerProb),
          ControlUpperProb = CollapseInputVector(ScenarioObject$ControlUpperProb),
          StandardizedShift = CollapseInputVector(ScenarioObject$StandardizedShift),
          IntermittentMissingProbByVisit = CollapseInputVector(ScenarioObject$IntermittentMissingProbByVisit),
          TailDropoutHazardByVisit = CollapseInputVector(ScenarioObject$TailDropoutHazardByVisit),
          TruthRule = ScenarioObject$TruthRule,
          TruthOmega = ScenarioObject$TruthOmega,
          Rho = ScenarioObject$Rho,
          stringsAsFactors = FALSE
        )
      }
    )
  )
  
  list(
    StudyKind = "Rbmi",
    InputId = InputConfig$InputId,
    ScenarioSet = InputConfig$ScenarioSet,
    UseParallel = InputConfig$UseParallel,
    ForceRecompile = InputConfig$ForceRecompile,
    HermiteRule = HermiteRule,
    InputOutputDir = InputOutputDir,
    ScenarioObjects = ScenarioObjects,
    SettingsList = SettingsList,
    InputMetadata = InputMetadata,
    ScenarioMetadata = ScenarioMetadata
  )
}

BuildUnifiedInputObjectList <- function(InputConfigList, MasterOutputDir, MasterCmdStanOutputDir) {
  lapply(
    InputConfigList,
    function(InputConfig) {
      if (InputConfig$StudyKind == "PrimaryModel") {
        InputObject <- BuildInputObject(
          InputConfig = InputConfig,
          MasterOutputDir = MasterOutputDir,
          MasterCmdStanOutputDir = MasterCmdStanOutputDir
        )
        InputObject$StudyKind <- "PrimaryModel"
        InputObject$SettingsList$StudyKind <- "PrimaryModel"
        InputObject$SettingsList$SensitivityRuleList <- NULL
        InputObject$InputMetadata$StudyKind <- "PrimaryModel"
        InputObject$InputMetadata$SensitivityRules <- NA_character_
        InputObject$ScenarioMetadata$StudyKind <- "PrimaryModel"
        InputObject
      } else {
        BuildRbmiInputObject(
          InputConfig = InputConfig,
          MasterOutputDir = MasterOutputDir,
          MasterCmdStanOutputDir = MasterCmdStanOutputDir
        )
      }
    }
  )
}

BuildGlobalCorePlanUnified <- function(InputObjectList) {
  MaxChainsPerFit <- max(vapply(InputObjectList, function(X) X$InputMetadata$ChainsPerFit[1], numeric(1)))
  MinCoreFraction <- min(vapply(InputObjectList, function(X) X$InputMetadata$MaxCoreFraction[1], numeric(1)))
  
  BuildCorePlan(
    MaxCoreFraction = MinCoreFraction,
    ChainsPerFit = MaxChainsPerFit
  )
}

WriteRbmiScenarioTruthOutputs <- function(ScenarioObjects, OutputDir) {
  for (ScenarioObject in ScenarioObjects) {
    ScenarioDir <- file.path(OutputDir, ScenarioObject$Name)
    dir.create(ScenarioDir, recursive = TRUE, showWarnings = FALSE)
    
    TruthParameterTable <- data.frame(
      Scenario = ScenarioObject$Name,
      Visit = seq_len(length(ScenarioObject$Alpha)),
      AlphaTrue = ScenarioObject$Alpha,
      DeltaTrue = ScenarioObject$Delta,
      SigmaSdTrue = sqrt(diag(ScenarioObject$Sigma)),
      StandardizedShift = ScenarioObject$StandardizedShift,
      stringsAsFactors = FALSE
    )
    
    MissingnessDesign <- data.frame(
      Scenario = ScenarioObject$Name,
      Visit = seq_len(length(ScenarioObject$IntermittentMissingProbByVisit)),
      IntermittentMissingProb = ScenarioObject$IntermittentMissingProbByVisit,
      TailDropoutHazard = ScenarioObject$TailDropoutHazardByVisit,
      stringsAsFactors = FALSE
    )
    
    TruthRuleTable <- data.frame(
      Scenario = ScenarioObject$Name,
      TruthRule = ScenarioObject$TruthRule,
      TruthOmega = ScenarioObject$TruthOmega,
      stringsAsFactors = FALSE
    )
    
    write.csv(TruthParameterTable, file = file.path(ScenarioDir, "TruthParameters.csv"), row.names = FALSE)
    write.csv(ScenarioObject$Sigma, file = file.path(ScenarioDir, "TruthSigma.csv"), row.names = FALSE)
    write.csv(ScenarioObject$BoundaryTruth, file = file.path(ScenarioDir, "TruthBoundaryProbabilities.csv"), row.names = FALSE)
    write.csv(ScenarioObject$ScenarioCheck, file = file.path(ScenarioDir, "ScenarioCheck.csv"), row.names = FALSE)
    write.csv(MissingnessDesign, file = file.path(ScenarioDir, "MissingnessDesign.csv"), row.names = FALSE)
    write.csv(TruthRuleTable, file = file.path(ScenarioDir, "TruthRule.csv"), row.names = FALSE)
  }
}

BuildTaskMetadataUnified <- function(InputObject, ScenarioObject, SimulationId, TaskOutputDir, Treatment, LowerObserved, UpperObserved) {
  TaskMetadata <- data.frame(
    StudyKind = InputObject$StudyKind,
    InputId = InputObject$InputId,
    ScenarioSet = InputObject$ScenarioSet,
    Scenario = ScenarioObject$Name,
    Simulation = SimulationId,
    TaskOutputDir = normalizePath(TaskOutputDir, winslash = "/", mustWork = FALSE),
    ControlCount = sum(Treatment == 0),
    TreatmentCount = sum(Treatment == 1),
    LowerObserved = LowerObserved,
    UpperObserved = UpperObserved,
    NSubjects = InputObject$SettingsList$NSubjects,
    TVisits = InputObject$SettingsList$TVisits,
    ScoreStep = InputObject$SettingsList$ScoreStep,
    LowerBound = InputObject$SettingsList$LowerBound,
    UpperBound = InputObject$SettingsList$UpperBound,
    LowerThreshold = InputObject$SettingsList$LowerThreshold,
    UpperThreshold = InputObject$SettingsList$UpperThreshold,
    NSimPerScenario = InputObject$SettingsList$NSimPerScenario,
    Warmup = InputObject$SettingsList$Warmup,
    Sampling = InputObject$SettingsList$Sampling,
    ChainsPerFit = InputObject$SettingsList$ChainsPerFit,
    AdaptDelta = InputObject$SettingsList$AdaptDelta,
    MaxTreedepth = InputObject$SettingsList$MaxTreedepth,
    ModelNames = CollapseInputVector(InputObject$SettingsList$ModelNames),
    ControlLowerProb = CollapseInputVector(ScenarioObject$ControlLowerProb),
    ControlUpperProb = CollapseInputVector(ScenarioObject$ControlUpperProb),
    StandardizedShift = CollapseInputVector(ScenarioObject$StandardizedShift),
    Rho = ScenarioObject$Rho,
    stringsAsFactors = FALSE
  )
  
  if (InputObject$StudyKind == "PrimaryModel") {
    TaskMetadata$DropoutHazardByVisit <- CollapseInputVector(ScenarioObject$DropoutHazardByVisit)
    TaskMetadata$SensitivityRules <- NA_character_
    TaskMetadata$TruthRule <- NA_character_
    TaskMetadata$TruthOmega <- NA_real_
  } else {
    TaskMetadata$IntermittentMissingProbByVisit <- CollapseInputVector(ScenarioObject$IntermittentMissingProbByVisit)
    TaskMetadata$TailDropoutHazardByVisit <- CollapseInputVector(ScenarioObject$TailDropoutHazardByVisit)
    TaskMetadata$TruthRule <- ScenarioObject$TruthRule
    TaskMetadata$TruthOmega <- ScenarioObject$TruthOmega
    TaskMetadata$SensitivityRules <- CollapseSensitivityRuleList(InputObject$SettingsList$SensitivityRuleList)
  }
  
  TaskMetadata
}

CreateEmptyResultTables <- function() {
  list(
    Study1AlphaRecovery = data.frame(),
    Study1DeltaRecovery = data.frame(),
    Study1SigmaRecovery = data.frame(),
    Study1BoundaryRecovery = data.frame(),
    Study2ObservedMeanRecovery = data.frame(),
    Study2ContrastRecovery = data.frame(),
    Study2BoundaryRecovery = data.frame(),
    Study2SupportViolation = data.frame(),
    RbmiObservedMeanRecovery = data.frame(),
    RbmiContrastRecovery = data.frame(),
    FitDiagnostics = data.frame()
  )
}

AttachSimulationAndMetadata <- function(ResultTable, SimulationId, TaskMetadata) {
  if (is.null(ResultTable) || nrow(ResultTable) == 0) {
    return(ResultTable)
  }
  
  ResultTable$Simulation <- SimulationId
  AttachTaskMetadata(ResultTable, TaskMetadata)
}

BuildConditionalGaussian <- function(MuVec, SigmaMat, TargetIndex, ConditioningIndex = integer(0), ConditioningValues = numeric(0)) {
  if (length(TargetIndex) == 0) {
    return(list(
      Mean = numeric(0),
      Covariance = matrix(0, nrow = 0, ncol = 0)
    ))
  }
  
  if (length(ConditioningIndex) == 0) {
    return(list(
      Mean = MuVec[TargetIndex],
      Covariance = StabilizeCovariance(SigmaMat[TargetIndex, TargetIndex, drop = FALSE])
    ))
  }
  
  SigmaTargetTarget <- SigmaMat[TargetIndex, TargetIndex, drop = FALSE]
  SigmaTargetConditioning <- SigmaMat[TargetIndex, ConditioningIndex, drop = FALSE]
  SigmaConditioningConditioning <- SigmaMat[ConditioningIndex, ConditioningIndex, drop = FALSE]
  SigmaConditioningConditioning <- StabilizeCovariance(SigmaConditioningConditioning)
  
  MeanVec <- MuVec[TargetIndex] + SigmaTargetConditioning %*% solve(
    SigmaConditioningConditioning,
    ConditioningValues - MuVec[ConditioningIndex]
  )
  CovarianceMat <- SigmaTargetTarget - SigmaTargetConditioning %*% solve(
    SigmaConditioningConditioning,
    t(SigmaTargetConditioning)
  )
  CovarianceMat <- StabilizeCovariance(CovarianceMat)
  
  list(
    Mean = as.numeric(MeanVec),
    Covariance = CovarianceMat
  )
}

DrawGaussianVector <- function(MeanVec, CovarianceMat) {
  if (length(MeanVec) == 0) {
    return(numeric(0))
  }
  
  if (length(MeanVec) == 1) {
    return(stats::rnorm(1, mean = MeanVec[1], sd = sqrt(CovarianceMat[1, 1])))
  }
  
  as.numeric(
    mvtnorm::rmvnorm(
      1,
      mean = MeanVec,
      sigma = StabilizeCovariance(CovarianceMat)
    )
  )
}

ComputeRuleConditionalDistribution <- function(AlphaVec, DeltaVec, SigmaMat, ConditioningIndex, ConditioningValues, TargetIndex, Rule, Omega = NA_real_) {
  MuReference <- AlphaVec
  MuActive <- AlphaVec + DeltaVec
  
  MarDistribution <- BuildConditionalGaussian(
    MuVec = MuActive,
    SigmaMat = SigmaMat,
    TargetIndex = TargetIndex,
    ConditioningIndex = ConditioningIndex,
    ConditioningValues = ConditioningValues
  )
  
  if (Rule == "MAR") {
    return(MarDistribution)
  }
  
  ReferenceDistribution <- BuildConditionalGaussian(
    MuVec = MuReference,
    SigmaMat = SigmaMat,
    TargetIndex = TargetIndex,
    ConditioningIndex = ConditioningIndex,
    ConditioningValues = ConditioningValues
  )
  
  if (Rule == "CR") {
    return(ReferenceDistribution)
  }
  
  if (Rule == "J2R") {
    if (length(TargetIndex) == 0) {
      return(list(
        Mean = numeric(0),
        Covariance = matrix(0, nrow = 0, ncol = 0)
      ))
    }
    
    if (length(ConditioningIndex) == 0) {
      return(list(
        Mean = MuReference[TargetIndex],
        Covariance = MarDistribution$Covariance
      ))
    }
    
    SigmaTargetConditioning <- SigmaMat[TargetIndex, ConditioningIndex, drop = FALSE]
    SigmaConditioningConditioning <- SigmaMat[ConditioningIndex, ConditioningIndex, drop = FALSE]
    SigmaConditioningConditioning <- StabilizeCovariance(SigmaConditioningConditioning)
    
    MeanVec <- MuReference[TargetIndex] + SigmaTargetConditioning %*% solve(
      SigmaConditioningConditioning,
      ConditioningValues - MuActive[ConditioningIndex]
    )
    
    return(list(
      Mean = as.numeric(MeanVec),
      Covariance = MarDistribution$Covariance
    ))
  }
  
  if (Rule == "WJ2R") {
    J2rDistribution <- ComputeRuleConditionalDistribution(
      AlphaVec = AlphaVec,
      DeltaVec = DeltaVec,
      SigmaMat = SigmaMat,
      ConditioningIndex = ConditioningIndex,
      ConditioningValues = ConditioningValues,
      TargetIndex = TargetIndex,
      Rule = "J2R"
    )
    
    return(list(
      Mean = (1 - Omega) * MarDistribution$Mean + Omega * J2rDistribution$Mean,
      Covariance = MarDistribution$Covariance
    ))
  }
  
  stop("Unknown rule in ComputeRuleConditionalDistribution.")
}

BuildLossToFollowUpMasks <- function(NSubjects, TVisits, IntermittentMissingProbByVisit, TailDropoutHazardByVisit) {
  if (length(IntermittentMissingProbByVisit) != TVisits) {
    stop("IntermittentMissingProbByVisit must have length TVisits.")
  }
  
  if (length(TailDropoutHazardByVisit) != TVisits) {
    stop("TailDropoutHazardByVisit must have length TVisits.")
  }
  
  IntermittentMissingProbByVisit <- pmin(pmax(IntermittentMissingProbByVisit, 0), 1)
  TailDropoutHazardByVisit <- pmin(pmax(TailDropoutHazardByVisit, 0), 1)
  
  MissingMask <- matrix(FALSE, nrow = NSubjects, ncol = TVisits)
  PreTriggerMask <- matrix(FALSE, nrow = NSubjects, ncol = TVisits)
  PostTriggerMask <- matrix(FALSE, nrow = NSubjects, ncol = TVisits)
  TriggerVec <- rep(TVisits + 1L, NSubjects)
  LastObservedVisitVec <- integer(NSubjects)
  
  for (ISubj in seq_len(NSubjects)) {
    TailStart <- TVisits + 1L
    
    for (IVisit in seq_len(TVisits)) {
      DropNow <- stats::rbinom(1, size = 1, prob = TailDropoutHazardByVisit[IVisit]) == 1
      
      if (DropNow) {
        TailStart <- IVisit
        break
      }
    }
    
    CandidateMissing <- rep(FALSE, TVisits)
    
    if (TailStart > 1L) {
      CandidateMissing[seq_len(TailStart - 1L)] <- stats::rbinom(
        TailStart - 1L,
        size = 1,
        prob = IntermittentMissingProbByVisit[seq_len(TailStart - 1L)]
      ) == 1
    }
    
    if (TailStart <= TVisits) {
      CandidateMissing[TailStart:TVisits] <- TRUE
    }
    
    ObservedIndex <- which(!CandidateMissing)
    
    if (length(ObservedIndex) == 0) {
      TriggerValue <- 1L
      LastObservedVisit <- 0L
    } else {
      LastObservedVisit <- max(ObservedIndex)
      TriggerValue <- if (LastObservedVisit < TVisits) LastObservedVisit + 1L else TVisits + 1L
    }
    
    ThisPostTriggerMask <- rep(FALSE, TVisits)
    
    if (TriggerValue <= TVisits) {
      ThisPostTriggerMask[TriggerValue:TVisits] <- TRUE
    }
    
    ThisPreTriggerMask <- CandidateMissing & !ThisPostTriggerMask
    ThisMissingMask <- ThisPreTriggerMask | ThisPostTriggerMask
    
    MissingMask[ISubj, ] <- ThisMissingMask
    PreTriggerMask[ISubj, ] <- ThisPreTriggerMask
    PostTriggerMask[ISubj, ] <- ThisPostTriggerMask
    TriggerVec[ISubj] <- TriggerValue
    LastObservedVisitVec[ISubj] <- LastObservedVisit
  }
  
  list(
    MissingMask = MissingMask,
    PreTriggerMask = PreTriggerMask,
    PostTriggerMask = PostTriggerMask,
    TriggerVec = TriggerVec,
    LastObservedVisitVec = LastObservedVisitVec
  )
}

SummariseRbmiMissingInfo <- function(MissingMask, PreTriggerMask, PostTriggerMask) {
  data.frame(
    Visit = seq_len(ncol(MissingMask)),
    MissingCount = colSums(MissingMask),
    MissingProportion = colMeans(MissingMask),
    PreTriggerCount = colSums(PreTriggerMask),
    PreTriggerProportion = colMeans(PreTriggerMask),
    PostTriggerCount = colSums(PostTriggerMask),
    PostTriggerProportion = colMeans(PostTriggerMask),
    stringsAsFactors = FALSE
  )
}

ComputeCompleteDataTruth <- function(YCompleteMat, Treatment) {
  TVisits <- ncol(YCompleteMat)
  OutputList <- vector("list", 2 * TVisits)
  Counter <- 1L
  
  for (TreatmentValue in 0:1) {
    for (IVisit in seq_len(TVisits)) {
      OutputList[[Counter]] <- data.frame(
        Treatment = TreatmentValue,
        Visit = IVisit,
        TrueMean = mean(YCompleteMat[Treatment == TreatmentValue, IVisit]),
        stringsAsFactors = FALSE
      )
      Counter <- Counter + 1L
    }
  }
  
  MeanTruthTable <- bind_rows(OutputList)
  ContrastTruthTable <- MeanTruthTable %>%
    group_by(Visit) %>%
    summarise(
      TrueContrast = TrueMean[Treatment == 1] - TrueMean[Treatment == 0],
      .groups = "drop"
    )
  
  list(
    MeanTruthTable = MeanTruthTable,
    ContrastTruthTable = ContrastTruthTable
  )
}

SimulateRbmiDataset <- function(ScenarioObject, SettingsList, Treatment = NULL) {
  if (is.null(Treatment)) {
    Treatment <- BuildBalancedTreatmentVector(
      NSubjects = SettingsList$NSubjects
    )
  }
  
  MissingInfo <- BuildLossToFollowUpMasks(
    NSubjects = SettingsList$NSubjects,
    TVisits = SettingsList$TVisits,
    IntermittentMissingProbByVisit = ScenarioObject$IntermittentMissingProbByVisit,
    TailDropoutHazardByVisit = ScenarioObject$TailDropoutHazardByVisit
  )
  
  LatentCompleteMat <- matrix(NA_real_, nrow = SettingsList$NSubjects, ncol = SettingsList$TVisits)
  YCompleteMat <- matrix(NA_real_, nrow = SettingsList$NSubjects, ncol = SettingsList$TVisits)
  
  ReferenceMeanVec <- ScenarioObject$Alpha
  ActiveMeanVec <- ScenarioObject$Alpha + ScenarioObject$Delta
  
  for (ISubj in seq_len(SettingsList$NSubjects)) {
    if (Treatment[ISubj] == 0L) {
      LatentVec <- as.numeric(
        mvtnorm::rmvnorm(
          1,
          mean = ReferenceMeanVec,
          sigma = ScenarioObject$Sigma
        )
      )
    } else {
      LatentVec <- as.numeric(
        mvtnorm::rmvnorm(
          1,
          mean = ActiveMeanVec,
          sigma = ScenarioObject$Sigma
        )
      )
      
      TriggerValue <- MissingInfo$TriggerVec[ISubj]
      
      if (TriggerValue <= SettingsList$TVisits) {
        ConditioningIndex <- if (TriggerValue > 1L) seq_len(TriggerValue - 1L) else integer(0)
        TargetIndex <- TriggerValue:SettingsList$TVisits
        ConditioningValues <- if (length(ConditioningIndex) > 0) LatentVec[ConditioningIndex] else numeric(0)
        
        TruthDistribution <- ComputeRuleConditionalDistribution(
          AlphaVec = ScenarioObject$Alpha,
          DeltaVec = ScenarioObject$Delta,
          SigmaMat = ScenarioObject$Sigma,
          ConditioningIndex = ConditioningIndex,
          ConditioningValues = ConditioningValues,
          TargetIndex = TargetIndex,
          Rule = ScenarioObject$TruthRule,
          Omega = ScenarioObject$TruthOmega
        )
        
        LatentVec[TargetIndex] <- DrawGaussianVector(
          MeanVec = TruthDistribution$Mean,
          CovarianceMat = TruthDistribution$Covariance
        )
      }
    }
    
    LatentCompleteMat[ISubj, ] <- LatentVec
    
    for (IVisit in seq_len(SettingsList$TVisits)) {
      YCompleteMat[ISubj, IVisit] <- MapLatentToObserved(
        HValue = LatentVec[IVisit],
        LowerBound = SettingsList$LowerBound,
        UpperBound = SettingsList$UpperBound,
        LowerThreshold = SettingsList$LowerThreshold,
        UpperThreshold = SettingsList$UpperThreshold
      )
    }
  }
  
  YObservedMat <- YCompleteMat
  YObservedMat[MissingInfo$MissingMask] <- NA_real_
  
  list(
    Treatment = Treatment,
    MissingMask = MissingInfo$MissingMask,
    PreTriggerMask = MissingInfo$PreTriggerMask,
    PostTriggerMask = MissingInfo$PostTriggerMask,
    TriggerVec = MissingInfo$TriggerVec,
    LastObservedVisitVec = MissingInfo$LastObservedVisitVec,
    LatentCompleteMat = LatentCompleteMat,
    YCompleteMat = YCompleteMat,
    YObservedMat = YObservedMat,
    CompleteDataTruth = ComputeCompleteDataTruth(
      YCompleteMat = YCompleteMat,
      Treatment = Treatment
    )
  )
}

ExtractObservedLatentDrawArray <- function(FitObject, StanData, YMat, SettingsList) {
  AlphaDraws <- posterior::as_draws_matrix(FitObject$draws("Alpha"))
  NSavedDraws <- nrow(AlphaDraws)
  NSubjects <- nrow(YMat)
  TVisits <- ncol(YMat)
  
  HLowerDraws <- posterior::as_draws_matrix(FitObject$draws("HLower"))
  HUpperDraws <- posterior::as_draws_matrix(FitObject$draws("HUpper"))
  
  ObservedLatentArray <- array(NA_real_, dim = c(NSavedDraws, NSubjects, TVisits))
  
  for (ISubj in seq_len(NSubjects)) {
    NThis <- StanData$NObs[ISubj]
    
    if (NThis == 0) {
      next
    }
    
    for (J in seq_len(NThis)) {
      VisitIndex <- StanData$ObsIndex[ISubj, J]
      ObsType <- StanData$ObsTypePad[ISubj, J]
      
      if (ObsType == 1L) {
        LowerIndex <- StanData$LowerIndexPad[ISubj, J]
        ObservedLatentArray[, ISubj, VisitIndex] <- HLowerDraws[, LowerIndex]
      } else if (ObsType == 2L) {
        InteriorValue <- StanData$HInteriorPad[ISubj, J]
        ObservedLatentArray[, ISubj, VisitIndex] <- rep(InteriorValue, NSavedDraws)
      } else if (ObsType == 3L) {
        UpperIndex <- StanData$UpperIndexPad[ISubj, J]
        ObservedLatentArray[, ISubj, VisitIndex] <- HUpperDraws[, UpperIndex]
      }
    }
  }
  
  ObservedLatentArray
}

CompleteSubjectLatentUnderRule <- function(AlphaVec, DeltaVec, SigmaMat, TreatmentValue, ObservedLatentVec, PreTriggerIndex, PostTriggerIndex, SensitivityRule) {
  CompletedLatentVec <- as.numeric(ObservedLatentVec)
  ObservedIndex <- which(!is.na(CompletedLatentVec))
  
  if (TreatmentValue == 0L) {
    MissingIndex <- which(is.na(CompletedLatentVec))
    
    if (length(MissingIndex) > 0) {
      MissingDistribution <- BuildConditionalGaussian(
        MuVec = AlphaVec,
        SigmaMat = SigmaMat,
        TargetIndex = MissingIndex,
        ConditioningIndex = ObservedIndex,
        ConditioningValues = if (length(ObservedIndex) > 0) CompletedLatentVec[ObservedIndex] else numeric(0)
      )
      
      CompletedLatentVec[MissingIndex] <- DrawGaussianVector(
        MeanVec = MissingDistribution$Mean,
        CovarianceMat = MissingDistribution$Covariance
      )
    }
    
    return(CompletedLatentVec)
  }
  
  if (length(PreTriggerIndex) > 0) {
    PreDistribution <- BuildConditionalGaussian(
      MuVec = AlphaVec + DeltaVec,
      SigmaMat = SigmaMat,
      TargetIndex = PreTriggerIndex,
      ConditioningIndex = ObservedIndex,
      ConditioningValues = if (length(ObservedIndex) > 0) CompletedLatentVec[ObservedIndex] else numeric(0)
    )
    
    CompletedLatentVec[PreTriggerIndex] <- DrawGaussianVector(
      MeanVec = PreDistribution$Mean,
      CovarianceMat = PreDistribution$Covariance
    )
  }
  
  ConditioningIndex <- which(!is.na(CompletedLatentVec))
  
  if (length(PostTriggerIndex) > 0) {
    PostDistribution <- ComputeRuleConditionalDistribution(
      AlphaVec = AlphaVec,
      DeltaVec = DeltaVec,
      SigmaMat = SigmaMat,
      ConditioningIndex = ConditioningIndex,
      ConditioningValues = CompletedLatentVec[ConditioningIndex],
      TargetIndex = PostTriggerIndex,
      Rule = SensitivityRule$Rule,
      Omega = if (is.null(SensitivityRule$Omega)) NA_real_ else SensitivityRule$Omega
    )
    
    CompletedLatentVec[PostTriggerIndex] <- DrawGaussianVector(
      MeanVec = PostDistribution$Mean,
      CovarianceMat = PostDistribution$Covariance
    )
  }
  
  CompletedLatentVec
}

ComputeRbmiObservedMeanDrawArray <- function(CoreDraws, ObservedLatentArray, Treatment, PreTriggerMask, PostTriggerMask, SettingsList, SensitivityRule) {
  NSavedDraws <- nrow(CoreDraws$AlphaDraws)
  NSubjects <- dim(ObservedLatentArray)[2]
  TVisits <- dim(ObservedLatentArray)[3]
  MeanArray <- array(NA_real_, dim = c(NSavedDraws, 2, TVisits))
  
  for (IDraw in seq_len(NSavedDraws)) {
    CompletedYMat <- matrix(NA_real_, nrow = NSubjects, ncol = TVisits)
    AlphaVec <- as.numeric(CoreDraws$AlphaDraws[IDraw, ])
    DeltaVec <- as.numeric(CoreDraws$DeltaDraws[IDraw, ])
    SigmaMat <- CoreDraws$SigmaArray[IDraw, , ]
    
    for (ISubj in seq_len(NSubjects)) {
      CompletedLatentVec <- CompleteSubjectLatentUnderRule(
        AlphaVec = AlphaVec,
        DeltaVec = DeltaVec,
        SigmaMat = SigmaMat,
        TreatmentValue = Treatment[ISubj],
        ObservedLatentVec = ObservedLatentArray[IDraw, ISubj, ],
        PreTriggerIndex = which(PreTriggerMask[ISubj, ]),
        PostTriggerIndex = which(PostTriggerMask[ISubj, ]),
        SensitivityRule = SensitivityRule
      )
      
      for (IVisit in seq_len(TVisits)) {
        CompletedYMat[ISubj, IVisit] <- MapLatentToObserved(
          HValue = CompletedLatentVec[IVisit],
          LowerBound = SettingsList$LowerBound,
          UpperBound = SettingsList$UpperBound,
          LowerThreshold = SettingsList$LowerThreshold,
          UpperThreshold = SettingsList$UpperThreshold
        )
      }
    }
    
    MeanArray[IDraw, 1, ] <- colMeans(CompletedYMat[Treatment == 0, , drop = FALSE])
    MeanArray[IDraw, 2, ] <- colMeans(CompletedYMat[Treatment == 1, , drop = FALSE])
  }
  
  MeanArray
}

ExtractRbmiObservedMeanRecovery <- function(MeanArray, TruthTable, ScenarioName, SimulationId, ModelName, SensitivityRuleName) {
  OutputList <- vector("list", nrow(TruthTable))
  
  for (IRow in seq_len(nrow(TruthTable))) {
    TreatmentValue <- TruthTable$Treatment[IRow]
    VisitValue <- TruthTable$Visit[IRow]
    DrawVec <- MeanArray[, TreatmentValue + 1, VisitValue]
    Quantiles <- quantile(DrawVec, probs = c(0.025, 0.975), names = FALSE)
    TrueValue <- TruthTable$TrueMean[IRow]
    
    OutputList[[IRow]] <- data.frame(
      Scenario = ScenarioName,
      Simulation = SimulationId,
      Model = ModelName,
      SensitivityRule = SensitivityRuleName,
      Treatment = TreatmentValue,
      Visit = VisitValue,
      TrueValue = TrueValue,
      PosteriorMean = mean(DrawVec),
      PosteriorSd = sd(DrawVec),
      Q025 = Quantiles[1],
      Q975 = Quantiles[2],
      Bias = mean(DrawVec) - TrueValue,
      Covered95 = Quantiles[1] <= TrueValue & Quantiles[2] >= TrueValue,
      stringsAsFactors = FALSE
    )
  }
  
  bind_rows(OutputList)
}

ExtractRbmiContrastRecovery <- function(MeanArray, TruthTable, ScenarioName, SimulationId, ModelName, SensitivityRuleName) {
  OutputList <- vector("list", nrow(TruthTable))
  
  for (IRow in seq_len(nrow(TruthTable))) {
    VisitValue <- TruthTable$Visit[IRow]
    DrawVec <- MeanArray[, 2, VisitValue] - MeanArray[, 1, VisitValue]
    Quantiles <- quantile(DrawVec, probs = c(0.025, 0.975), names = FALSE)
    TrueValue <- TruthTable$TrueContrast[IRow]
    
    OutputList[[IRow]] <- data.frame(
      Scenario = ScenarioName,
      Simulation = SimulationId,
      Model = ModelName,
      SensitivityRule = SensitivityRuleName,
      Visit = VisitValue,
      TrueValue = TrueValue,
      PosteriorMean = mean(DrawVec),
      PosteriorSd = sd(DrawVec),
      Q025 = Quantiles[1],
      Q975 = Quantiles[2],
      Bias = mean(DrawVec) - TrueValue,
      Covered95 = Quantiles[1] <= TrueValue & Quantiles[2] >= TrueValue,
      stringsAsFactors = FALSE
    )
  }
  
  bind_rows(OutputList)
}

RunOneModelFitUnified <- function(ModelName, YMat, Treatment, ScenarioObject, SettingsList, ModelObjectList, HermiteRule, TaskOutputDir, StudyKind, AnalysisContext = NULL) {
  EmptyResults <- CreateEmptyResultTables()
  
  if (StudyKind == "Rbmi" && ModelName != "MixedBoundary") {
    return(c(
      list(
        Success = FALSE,
        ErrorMessage = "RBMI simulations currently support MixedBoundary only."
      ),
      EmptyResults
    ))
  }
  
  if (ModelName == "MixedBoundary") {
    StanData <- BuildMixedStanData(
      YMat = YMat,
      Treatment = Treatment,
      LowerBound = SettingsList$LowerBound,
      UpperBound = SettingsList$UpperBound,
      LowerThreshold = SettingsList$LowerThreshold,
      UpperThreshold = SettingsList$UpperThreshold
    )
    
    InitFunction <- MakeMixedStanInitFunction(
      YMat = YMat,
      Treatment = Treatment,
      StanData = StanData,
      LowerBound = SettingsList$LowerBound,
      UpperBound = SettingsList$UpperBound,
      LowerThreshold = SettingsList$LowerThreshold,
      UpperThreshold = SettingsList$UpperThreshold
    )
    
    ModelObject <- ModelObjectList$MixedBoundary
  } else if (ModelName == "RawGaussian") {
    StanData <- BuildGenericGaussianStanData(
      ObservedMat = YMat,
      Treatment = Treatment
    )
    
    InitFunction <- MakeGenericGaussianInitFunction(
      ObservedMat = YMat,
      Treatment = Treatment
    )
    
    ModelObject <- ModelObjectList$GenericGaussian
  } else if (ModelName == "ContinuousBounded") {
    HObservedMat <- BuildContinuousHMatrix(
      YMat = YMat,
      LowerBound = SettingsList$LowerBound,
      UpperBound = SettingsList$UpperBound,
      ScoreStep = SettingsList$ScoreStep
    )
    
    StanData <- BuildGenericGaussianStanData(
      ObservedMat = HObservedMat,
      Treatment = Treatment
    )
    
    InitFunction <- MakeGenericGaussianInitFunction(
      ObservedMat = HObservedMat,
      Treatment = Treatment
    )
    
    ModelObject <- ModelObjectList$GenericGaussian
  } else {
    stop("Unknown model name in RunOneModelFitUnified.")
  }
  
  if (isTRUE(KeepCmdStanFiles) || isTRUE(KeepFailedCmdStanFiles)) {
    ModelOutputDir <- file.path(TaskOutputDir, ModelName)
  } else {
    ModelOutputDir <- tempfile(pattern = paste0(ModelName, "_"), tmpdir = tempdir())
  }
  dir.create(ModelOutputDir, recursive = TRUE, showWarnings = FALSE)
  
  SampleArgs <- list(
    data = StanData,
    chains = SettingsList$ChainsPerFit,
    parallel_chains = SettingsList$ParallelChainsPerFit,
    iter_warmup = SettingsList$Warmup,
    iter_sampling = SettingsList$Sampling,
    init = InitFunction,
    adapt_delta = SettingsList$AdaptDelta,
    max_treedepth = SettingsList$MaxTreedepth,
    output_dir = ModelOutputDir,
    output_basename = ModelName,
    refresh = 0
  )
  
  FitObject <- tryCatch(
    do.call(ModelObject$sample, SampleArgs),
    error = function(E) E
  )
  
  if (inherits(FitObject, "error")) {
    CleanupModelOutputDir(
      ModelOutputDir = ModelOutputDir,
      KeepCmdStanFiles = KeepCmdStanFiles,
      KeepFailedCmdStanFiles = KeepFailedCmdStanFiles,
      Success = FALSE
    )
    
    return(c(
      list(
        Success = FALSE,
        ErrorMessage = paste("Sampling failed:", conditionMessage(FitObject))
      ),
      EmptyResults
    ))
  }
  
  ExtractionResult <- tryCatch(
    {
      CoreDraws <- ExtractCoreDraws(FitObject = FitObject, TVisits = SettingsList$TVisits)
      FitDiagnostics <- ExtractFitDiagnostics(
        FitObject = FitObject,
        ScenarioName = ScenarioObject$Name,
        SimulationId = NA_integer_,
        ModelName = ModelName
      )
      
      if (StudyKind == "PrimaryModel") {
        MeanArray <- ComputeObservedMeanDrawArray(
          ModelName = ModelName,
          AlphaDraws = CoreDraws$AlphaDraws,
          DeltaDraws = CoreDraws$DeltaDraws,
          SigmaArray = CoreDraws$SigmaArray,
          SettingsList = SettingsList,
          HermiteRule = HermiteRule
        )
        
        BoundaryArrayList <- ComputeBoundaryDrawArray(
          ModelName = ModelName,
          AlphaDraws = CoreDraws$AlphaDraws,
          DeltaDraws = CoreDraws$DeltaDraws,
          SigmaArray = CoreDraws$SigmaArray,
          SettingsList = SettingsList
        )
        
        SupportArrayList <- ComputeSupportViolationDrawArray(
          ModelName = ModelName,
          AlphaDraws = CoreDraws$AlphaDraws,
          DeltaDraws = CoreDraws$DeltaDraws,
          SigmaArray = CoreDraws$SigmaArray,
          SettingsList = SettingsList
        )
        
        Study1AlphaRecovery <- data.frame()
        Study1DeltaRecovery <- data.frame()
        Study1SigmaRecovery <- data.frame()
        Study1BoundaryRecovery <- data.frame()
        
        if (ModelName == "MixedBoundary") {
          Study1AlphaRecovery <- ExtractStudy1VectorRecovery(
            FitObject = FitObject,
            VariableName = "Alpha",
            TrueVector = ScenarioObject$Alpha,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_
          )
          
          Study1DeltaRecovery <- ExtractStudy1VectorRecovery(
            FitObject = FitObject,
            VariableName = "Delta",
            TrueVector = ScenarioObject$Delta,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_
          )
          
          Study1SigmaRecovery <- ExtractStudy1SigmaRecovery(
            SigmaArray = CoreDraws$SigmaArray,
            SigmaTrue = ScenarioObject$Sigma,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_
          )
          
          Study1BoundaryRecovery <- ExtractStudy1BoundaryRecovery(
            CoreDraws = CoreDraws,
            BoundaryTruth = ScenarioObject$BoundaryTruth,
            SettingsList = SettingsList,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_
          )
        }
        
        ExtractionPayload <- list(
          Success = TRUE,
          ErrorMessage = "",
          Study1AlphaRecovery = Study1AlphaRecovery,
          Study1DeltaRecovery = Study1DeltaRecovery,
          Study1SigmaRecovery = Study1SigmaRecovery,
          Study1BoundaryRecovery = Study1BoundaryRecovery,
          Study2ObservedMeanRecovery = ExtractStudy2ObservedMeanRecovery(
            MeanArray = MeanArray,
            TruthTable = ScenarioObject$ObservedTruth$MeanTruthTable,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_,
            ModelName = ModelName
          ),
          Study2ContrastRecovery = ExtractStudy2ContrastRecovery(
            MeanArray = MeanArray,
            TruthTable = ScenarioObject$ObservedTruth$ContrastTruthTable,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_,
            ModelName = ModelName
          ),
          Study2BoundaryRecovery = ExtractStudy2BoundaryRecovery(
            BoundaryArrayList = BoundaryArrayList,
            TruthTable = ScenarioObject$ObservedTruth$BoundaryTruthTable,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_,
            ModelName = ModelName
          ),
          Study2SupportViolation = ExtractStudy2SupportViolationSummary(
            SupportArrayList = SupportArrayList,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_,
            ModelName = ModelName
          ),
          RbmiObservedMeanRecovery = data.frame(),
          RbmiContrastRecovery = data.frame(),
          FitDiagnostics = FitDiagnostics
        )
      } else {
        ObservedLatentArray <- ExtractObservedLatentDrawArray(
          FitObject = FitObject,
          StanData = StanData,
          YMat = YMat,
          SettingsList = SettingsList
        )
        
        RbmiObservedMeanRecoveryList <- vector("list", length(SettingsList$SensitivityRuleList))
        RbmiContrastRecoveryList <- vector("list", length(SettingsList$SensitivityRuleList))
        
        for (IRule in seq_along(SettingsList$SensitivityRuleList)) {
          SensitivityRule <- SettingsList$SensitivityRuleList[[IRule]]
          
          MeanArray <- ComputeRbmiObservedMeanDrawArray(
            CoreDraws = CoreDraws,
            ObservedLatentArray = ObservedLatentArray,
            Treatment = Treatment,
            PreTriggerMask = AnalysisContext$PreTriggerMask,
            PostTriggerMask = AnalysisContext$PostTriggerMask,
            SettingsList = SettingsList,
            SensitivityRule = SensitivityRule
          )
          
          RbmiObservedMeanRecoveryList[[IRule]] <- ExtractRbmiObservedMeanRecovery(
            MeanArray = MeanArray,
            TruthTable = AnalysisContext$CompleteDataTruth$MeanTruthTable,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_,
            ModelName = ModelName,
            SensitivityRuleName = SensitivityRule$Name
          )
          
          RbmiContrastRecoveryList[[IRule]] <- ExtractRbmiContrastRecovery(
            MeanArray = MeanArray,
            TruthTable = AnalysisContext$CompleteDataTruth$ContrastTruthTable,
            ScenarioName = ScenarioObject$Name,
            SimulationId = NA_integer_,
            ModelName = ModelName,
            SensitivityRuleName = SensitivityRule$Name
          )
        }
        
        ExtractionPayload <- list(
          Success = TRUE,
          ErrorMessage = "",
          Study1AlphaRecovery = data.frame(),
          Study1DeltaRecovery = data.frame(),
          Study1SigmaRecovery = data.frame(),
          Study1BoundaryRecovery = data.frame(),
          Study2ObservedMeanRecovery = data.frame(),
          Study2ContrastRecovery = data.frame(),
          Study2BoundaryRecovery = data.frame(),
          Study2SupportViolation = data.frame(),
          RbmiObservedMeanRecovery = bind_rows(RbmiObservedMeanRecoveryList),
          RbmiContrastRecovery = bind_rows(RbmiContrastRecoveryList),
          FitDiagnostics = FitDiagnostics
        )
      }
      
      ExtractionPayload
    },
    error = function(E) E
  )
  
  if (inherits(ExtractionResult, "error")) {
    CleanupModelOutputDir(
      ModelOutputDir = ModelOutputDir,
      KeepCmdStanFiles = KeepCmdStanFiles,
      KeepFailedCmdStanFiles = KeepFailedCmdStanFiles,
      Success = FALSE
    )
    
    return(c(
      list(
        Success = FALSE,
        ErrorMessage = paste("Post-fit extraction failed:", conditionMessage(ExtractionResult))
      ),
      EmptyResults
    ))
  }
  
  CleanupModelOutputDir(
    ModelOutputDir = ModelOutputDir,
    KeepCmdStanFiles = KeepCmdStanFiles,
    KeepFailedCmdStanFiles = KeepFailedCmdStanFiles,
    Success = TRUE
  )
  
  ExtractionResult
}

RunOneSimulationTaskUnified <- function(TaskRow, InputObjectList, ModelObjectList) {
  InputIndex <- as.integer(TaskRow$InputIndex)
  ScenarioIndex <- as.integer(TaskRow$ScenarioIndex)
  SimulationId <- as.integer(TaskRow$SimulationId)
  
  InputObject <- InputObjectList[[InputIndex]]
  SettingsList <- InputObject$SettingsList
  HermiteRule <- InputObject$HermiteRule
  ScenarioObject <- InputObject$ScenarioObjects[[ScenarioIndex]]
  ScenarioName <- ScenarioObject$Name
  StudyKind <- InputObject$StudyKind
  
  TaskOutputDir <- file.path(
    SettingsList$CmdStanOutputDir,
    ScenarioName,
    paste0("Sim", sprintf("%04d", SimulationId))
  )
  dir.create(TaskOutputDir, recursive = TRUE, showWarnings = FALSE)
  
  Treatment <- BuildBalancedTreatmentVector(
    NSubjects = SettingsList$NSubjects
  )
  
  if (StudyKind == "PrimaryModel") {
    MissingMask <- BuildMonotoneDropoutMask(
      NSubjects = SettingsList$NSubjects,
      TVisits = SettingsList$TVisits,
      DropoutHazardByVisit = ScenarioObject$DropoutHazardByVisit
    )
    
    YObservedMat <- SimulateMixedDataset(
      AlphaVec = ScenarioObject$Alpha,
      DeltaVec = ScenarioObject$Delta,
      SigmaMat = ScenarioObject$Sigma,
      Treatment = Treatment,
      MissingMask = MissingMask,
      LowerBound = SettingsList$LowerBound,
      UpperBound = SettingsList$UpperBound,
      LowerThreshold = SettingsList$LowerThreshold,
      UpperThreshold = SettingsList$UpperThreshold
    )
    
    MissingSummary <- SummariseMissingMask(MissingMask)
    AnalysisContext <- NULL
  } else {
    SimulatedDataset <- SimulateRbmiDataset(
      ScenarioObject = ScenarioObject,
      SettingsList = SettingsList,
      Treatment = Treatment
    )
    
    Treatment <- SimulatedDataset$Treatment
    MissingMask <- SimulatedDataset$MissingMask
    YObservedMat <- SimulatedDataset$YObservedMat
    MissingSummary <- SummariseRbmiMissingInfo(
      MissingMask = SimulatedDataset$MissingMask,
      PreTriggerMask = SimulatedDataset$PreTriggerMask,
      PostTriggerMask = SimulatedDataset$PostTriggerMask
    )
    AnalysisContext <- SimulatedDataset
  }
  
  LowerObserved <- sum(YObservedMat <= SettingsList$LowerBound + 1e-12, na.rm = TRUE)
  UpperObserved <- sum(YObservedMat >= SettingsList$UpperBound - 1e-12, na.rm = TRUE)
  
  TaskMetadata <- BuildTaskMetadataUnified(
    InputObject = InputObject,
    ScenarioObject = ScenarioObject,
    SimulationId = SimulationId,
    TaskOutputDir = TaskOutputDir,
    Treatment = Treatment,
    LowerObserved = LowerObserved,
    UpperObserved = UpperObserved
  )
  
  MissingSummary <- AttachTaskMetadata(MissingSummary, TaskMetadata)
  
  ModelResults <- lapply(
    seq_along(SettingsList$ModelNames),
    function(IModel) {
      ModelName <- SettingsList$ModelNames[IModel]
      
      Result <- RunOneModelFitUnified(
        ModelName = ModelName,
        YMat = YObservedMat,
        Treatment = Treatment,
        ScenarioObject = ScenarioObject,
        SettingsList = SettingsList,
        ModelObjectList = ModelObjectList,
        HermiteRule = HermiteRule,
        TaskOutputDir = TaskOutputDir,
        StudyKind = StudyKind,
        AnalysisContext = AnalysisContext
      )
      
      StatusFrame <- data.frame(
        Model = ModelName,
        Success = Result$Success,
        ErrorMessage = Result$ErrorMessage,
        stringsAsFactors = FALSE
      )
      StatusFrame <- AttachTaskMetadata(StatusFrame, TaskMetadata)
      
      ResultTableNames <- c(
        "Study1AlphaRecovery",
        "Study1DeltaRecovery",
        "Study1SigmaRecovery",
        "Study1BoundaryRecovery",
        "Study2ObservedMeanRecovery",
        "Study2ContrastRecovery",
        "Study2BoundaryRecovery",
        "Study2SupportViolation",
        "RbmiObservedMeanRecovery",
        "RbmiContrastRecovery",
        "FitDiagnostics"
      )
      
      for (TableName in ResultTableNames) {
        Result[[TableName]] <- AttachSimulationAndMetadata(
          ResultTable = Result[[TableName]],
          SimulationId = SimulationId,
          TaskMetadata = TaskMetadata
        )
      }
      
      Result$SimulationStatus <- StatusFrame
      Result
    }
  )
  
  OutputList <- list(
    MissingSummary = MissingSummary,
    SimulationStatus = bind_rows(lapply(ModelResults, function(X) X$SimulationStatus)),
    Study1AlphaRecovery = bind_rows(lapply(ModelResults, function(X) X$Study1AlphaRecovery)),
    Study1DeltaRecovery = bind_rows(lapply(ModelResults, function(X) X$Study1DeltaRecovery)),
    Study1SigmaRecovery = bind_rows(lapply(ModelResults, function(X) X$Study1SigmaRecovery)),
    Study1BoundaryRecovery = bind_rows(lapply(ModelResults, function(X) X$Study1BoundaryRecovery)),
    Study2ObservedMeanRecovery = bind_rows(lapply(ModelResults, function(X) X$Study2ObservedMeanRecovery)),
    Study2ContrastRecovery = bind_rows(lapply(ModelResults, function(X) X$Study2ContrastRecovery)),
    Study2BoundaryRecovery = bind_rows(lapply(ModelResults, function(X) X$Study2BoundaryRecovery)),
    Study2SupportViolation = bind_rows(lapply(ModelResults, function(X) X$Study2SupportViolation)),
    RbmiObservedMeanRecovery = bind_rows(lapply(ModelResults, function(X) X$RbmiObservedMeanRecovery)),
    RbmiContrastRecovery = bind_rows(lapply(ModelResults, function(X) X$RbmiContrastRecovery)),
    FitDiagnostics = bind_rows(lapply(ModelResults, function(X) X$FitDiagnostics))
  )
  
  CleanupTaskOutputDir(
    TaskOutputDir = TaskOutputDir,
    KeepCmdStanFiles = KeepCmdStanFiles
  )
  
  OutputList
}

SafeRunOneSimulationTaskUnified <- function(TaskRow, InputObjectList, ModelObjectList) {
  tryCatch(
    RunOneSimulationTaskUnified(
      TaskRow = TaskRow,
      InputObjectList = InputObjectList,
      ModelObjectList = ModelObjectList
    ),
    error = function(E) {
      list(
        MissingSummary = data.frame(),
        SimulationStatus = data.frame(
          StudyKind = NA_character_,
          InputId = as.character(TaskRow$InputId),
          ScenarioSet = as.character(TaskRow$ScenarioSet),
          Scenario = as.character(TaskRow$Scenario),
          Simulation = as.integer(TaskRow$SimulationId),
          Model = NA_character_,
          Success = FALSE,
          ErrorMessage = paste("Task-level failure:", conditionMessage(E)),
          ControlCount = NA_real_,
          TreatmentCount = NA_real_,
          LowerObserved = NA_real_,
          UpperObserved = NA_real_,
          stringsAsFactors = FALSE
        ),
        Study1AlphaRecovery = data.frame(),
        Study1DeltaRecovery = data.frame(),
        Study1SigmaRecovery = data.frame(),
        Study1BoundaryRecovery = data.frame(),
        Study2ObservedMeanRecovery = data.frame(),
        Study2ContrastRecovery = data.frame(),
        Study2BoundaryRecovery = data.frame(),
        Study2SupportViolation = data.frame(),
        RbmiObservedMeanRecovery = data.frame(),
        RbmiContrastRecovery = data.frame(),
        FitDiagnostics = data.frame()
      )
    }
  )
}

# User-edit section ------------------------------------------------------------

MasterStudyName <- "IntegratedStudy5Study6"
RunMode <- "Overnight50"

if (RunMode == "SmokeTest") {
  PrimaryNSim <- 2
  RbmiNSim <- 2
  WarmupIter <- 250
  SamplingIter <- 250
  UseParallelFlag <- FALSE
  MaxCoreFraction <- 0.50
} else if (RunMode == "Overnight50") {
  PrimaryNSim <- 50
  RbmiNSim <- 50
  WarmupIter <- 1000
  SamplingIter <- 1000
  UseParallelFlag <- TRUE
  MaxCoreFraction <- 0.80
} else if (RunMode == "Production") {
  PrimaryNSim <- 500
  RbmiNSim <- 500
  WarmupIter <- 1000
  SamplingIter <- 1000
  UseParallelFlag <- TRUE
  MaxCoreFraction <- 0.80
} else {
  stop("RunMode must be either 'SmokeTest', 'Overnight50', or 'Production'.")
}

PrimaryBaseScenarioList <- list(
  list(
    Name = "SparseBoundary",
    ControlLowerProb = c(0.01, 0.01, 0.02, 0.02, 0.03),
    ControlUpperProb = c(0.03, 0.02, 0.02, 0.01, 0.01),
    StandardizedShift = c(0.00, -0.10, -0.15, -0.15, -0.20),
    Rho = 0.60,
    DropoutHazardByVisit = c(0.00, 0.03, 0.05, 0.07, 0.09)
  ),
  list(
    Name = "ModerateFloor",
    ControlLowerProb = c(0.01, 0.03, 0.05, 0.08, 0.12),
    ControlUpperProb = c(0.08, 0.05, 0.03, 0.02, 0.01),
    StandardizedShift = c(0.00, -0.15, -0.22, -0.28, -0.35),
    Rho = 0.70,
    DropoutHazardByVisit = c(0.00, 0.04, 0.06, 0.08, 0.10)
  ),
  list(
    Name = "AggressiveCeiling",
    ControlLowerProb = c(0.05, 0.03, 0.015, 0.008, 0.004),
    ControlUpperProb = c(0.02, 0.05, 0.10, 0.18, 0.28),
    StandardizedShift = c(0.00, 0.30, 0.45, 0.60, 0.75),
    Rho = 0.75,
    DropoutHazardByVisit = c(0.00, 0.04, 0.06, 0.08, 0.10)
  ),
  list(
    Name = "AggressiveBothBounds",
    ControlLowerProb = c(0.08, 0.10, 0.12, 0.14, 0.16),
    ControlUpperProb = c(0.08, 0.10, 0.12, 0.14, 0.16),
    StandardizedShift = c(0.00, 0.08, 0.10, 0.08, 0.06),
    Rho = 0.70,
    DropoutHazardByVisit = c(0.00, 0.04, 0.06, 0.08, 0.10)
  )
)

BaseSensitivityRuleList <- list(
  list(Name = "MAR", Rule = "MAR"),
  list(Name = "WJ2R_50", Rule = "WJ2R", Omega = 0.50),
  list(Name = "J2R", Rule = "J2R"),
  list(Name = "CR", Rule = "CR")
)

RbmiSupportTemplateList <- list(
  list(
    SupportName = "ModerateFloor",
    ControlLowerProb = c(0.01, 0.03, 0.05, 0.08, 0.12),
    ControlUpperProb = c(0.08, 0.05, 0.03, 0.02, 0.01),
    StandardizedShift = c(0.00, -0.15, -0.22, -0.28, -0.35),
    Rho = 0.70,
    IntermittentMissingProbByVisit = c(0.01, 0.03, 0.04, 0.05, 0.05),
    TailDropoutHazardByVisit = c(0.00, 0.02, 0.04, 0.06, 0.08)
  ),
  list(
    SupportName = "AggressiveBothBounds",
    ControlLowerProb = c(0.08, 0.10, 0.12, 0.14, 0.16),
    ControlUpperProb = c(0.08, 0.10, 0.12, 0.14, 0.16),
    StandardizedShift = c(0.00, 0.15, 0.20, 0.20, 0.18),
    Rho = 0.70,
    IntermittentMissingProbByVisit = c(0.01, 0.03, 0.04, 0.05, 0.05),
    TailDropoutHazardByVisit = c(0.00, 0.04, 0.08, 0.12, 0.16)
  )
)

RbmiTruthDefinitionList <- list(
  list(NameSuffix = "MarTruth", TruthRule = "MAR", TruthOmega = NA_real_),
  list(NameSuffix = "J2RTruth", TruthRule = "J2R", TruthOmega = NA_real_),
  list(NameSuffix = "CRTruth", TruthRule = "CR", TruthOmega = NA_real_),
  list(NameSuffix = "WJ2R50Truth", TruthRule = "WJ2R", TruthOmega = 0.50)
)

BuildRbmiScenarioList <- function(RbmiSupportTemplateList, RbmiTruthDefinitionList) {
  ScenarioList <- vector("list", length(RbmiSupportTemplateList) * length(RbmiTruthDefinitionList))
  Counter <- 1L
  
  for (ISupport in seq_along(RbmiSupportTemplateList)) {
    SupportTemplate <- RbmiSupportTemplateList[[ISupport]]
    
    for (ITruth in seq_along(RbmiTruthDefinitionList)) {
      TruthDefinition <- RbmiTruthDefinitionList[[ITruth]]
      
      ScenarioList[[Counter]] <- list(
        Name = paste0(SupportTemplate$SupportName, TruthDefinition$NameSuffix),
        ControlLowerProb = SupportTemplate$ControlLowerProb,
        ControlUpperProb = SupportTemplate$ControlUpperProb,
        StandardizedShift = SupportTemplate$StandardizedShift,
        Rho = SupportTemplate$Rho,
        IntermittentMissingProbByVisit = SupportTemplate$IntermittentMissingProbByVisit,
        TailDropoutHazardByVisit = SupportTemplate$TailDropoutHazardByVisit,
        TruthRule = TruthDefinition$TruthRule,
        TruthOmega = TruthDefinition$TruthOmega
      )
      Counter <- Counter + 1L
    }
  }
  
  ScenarioList
}

RbmiScenarioList <- BuildRbmiScenarioList(
  RbmiSupportTemplateList = RbmiSupportTemplateList,
  RbmiTruthDefinitionList = RbmiTruthDefinitionList
)

ScenarioOrder <- unique(c(
  ScenarioOrder,
  vapply(RbmiScenarioList, function(X) X$Name, character(1))
))

InputConfigList <- list(
  list(
    StudyKind = "PrimaryModel",
    InputId = "Sec5PrimaryN50",
    ScenarioSet = "Section5Primary",
    NSubjects = 50,
    TVisits = 5,
    ScoreStep = 1,
    LowerBound = 0,
    UpperBound = 63,
    NSimPerScenario = PrimaryNSim,
    Warmup = WarmupIter,
    Sampling = SamplingIter,
    ChainsPerFit = 2,
    MaxCoreFraction = MaxCoreFraction,
    AdaptDelta = 0.95,
    MaxTreedepth = 10,
    ForceRecompile = FALSE,
    UseParallel = UseParallelFlag,
    HermiteNodes = 20,
    ModelNames = c("RawGaussian", "ContinuousBounded", "MixedBoundary"),
    ScenarioList = PrimaryBaseScenarioList
  ),
  list(
    StudyKind = "Rbmi",
    InputId = "Sec6RbmiN50",
    ScenarioSet = "Section6Rbmi",
    NSubjects = 50,
    TVisits = 5,
    ScoreStep = 1,
    LowerBound = 0,
    UpperBound = 63,
    NSimPerScenario = RbmiNSim,
    Warmup = WarmupIter,
    Sampling = SamplingIter,
    ChainsPerFit = 2,
    MaxCoreFraction = MaxCoreFraction,
    AdaptDelta = 0.95,
    MaxTreedepth = 10,
    ForceRecompile = FALSE,
    UseParallel = UseParallelFlag,
    HermiteNodes = 20,
    ModelNames = c("MixedBoundary"),
    SensitivityRuleList = BaseSensitivityRuleList,
    ScenarioList = RbmiScenarioList
  )
)

ValidateUnifiedInputConfigList(InputConfigList = InputConfigList)

Timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
OutputDir <- file.path(getwd(), paste0(MasterStudyName, "_", Timestamp))
dir.create(OutputDir, recursive = TRUE, showWarnings = FALSE)

StanFileDir <- file.path(OutputDir, "StanFiles")
CmdStanOutputDir <- file.path(OutputDir, "CmdStanOutput")
dir.create(StanFileDir, recursive = TRUE, showWarnings = FALSE)
dir.create(CmdStanOutputDir, recursive = TRUE, showWarnings = FALSE)

options(cmdstanr_write_stan_file_dir = StanFileDir)
options(cmdstanr_output_dir = CmdStanOutputDir)

InputObjectList <- BuildUnifiedInputObjectList(
  InputConfigList = InputConfigList,
  MasterOutputDir = OutputDir,
  MasterCmdStanOutputDir = CmdStanOutputDir
)

InputConfigTable <- BuildInputConfigTable(InputObjectList)
ScenarioInputTable <- BuildScenarioInputTable(InputObjectList)
GlobalCorePlan <- BuildGlobalCorePlanUnified(InputObjectList)

write.csv(InputConfigTable, file = file.path(OutputDir, "InputConfigTable.csv"), row.names = FALSE)
write.csv(ScenarioInputTable, file = file.path(OutputDir, "ScenarioInputTable.csv"), row.names = FALSE)

ExecutionConfig <- InputConfigTable
ExecutionConfig$DetectedCores <- GlobalCorePlan$DetectedCores
ExecutionConfig$TotalCoreBudget <- GlobalCorePlan$TotalCoreBudget
ExecutionConfig$ConcurrentFits <- GlobalCorePlan$WorkerCount
ExecutionConfig$MaxParallelChainsPerFit <- GlobalCorePlan$ParallelChainsPerFit

for (InputObject in InputObjectList) {
  if (InputObject$StudyKind == "PrimaryModel") {
    WriteScenarioTruthOutputs(
      ScenarioObjects = InputObject$ScenarioObjects,
      OutputDir = file.path(InputObject$InputOutputDir, "ScenarioTruth")
    )
  } else {
    WriteRbmiScenarioTruthOutputs(
      ScenarioObjects = InputObject$ScenarioObjects,
      OutputDir = file.path(InputObject$InputOutputDir, "ScenarioTruth")
    )
  }
}

# Model compilation ------------------------------------------------------------

ModelFilesList <- list(
  MixedBoundary = PrepareStanModelFiles(
    ModelName = "MixedBoundaryLongitudinalIntegratedStudy",
    ModelCode = MixedBoundaryLongitudinal,
    ForceRecompile = any(vapply(InputObjectList, function(X) X$ForceRecompile, logical(1))),
    Quiet = TRUE
  ),
  GenericGaussian = PrepareStanModelFiles(
    ModelName = "GenericObservedGaussianLongitudinalIntegratedStudy",
    ModelCode = GenericObservedGaussianLongitudinal,
    ForceRecompile = any(vapply(InputObjectList, function(X) X$ForceRecompile, logical(1))),
    Quiet = TRUE
  )
)

MainModelList <- list(
  MixedBoundary = cmdstan_model(
    stan_file = ModelFilesList$MixedBoundary$StanFile,
    exe_file = ModelFilesList$MixedBoundary$ExeFile,
    compile = FALSE,
    quiet = TRUE
  ),
  GenericGaussian = cmdstan_model(
    stan_file = ModelFilesList$GenericGaussian$StanFile,
    exe_file = ModelFilesList$GenericGaussian$ExeFile,
    compile = FALSE,
    quiet = TRUE
  )
)

# Task setup -------------------------------------------------------------------

TaskTable <- BuildTaskTable(InputObjectList)

TaskList <- lapply(
  seq_len(nrow(TaskTable)),
  function(I) {
    as.list(TaskTable[I, ])
  }
)

# Parallel simulation loop -----------------------------------------------------

UseParallelNow <- any(vapply(InputObjectList, function(X) X$UseParallel, logical(1))) &&
  GlobalCorePlan$WorkerCount > 1L &&
  nrow(TaskTable) > 1L

write.csv(ExecutionConfig, file = file.path(OutputDir, "ExecutionConfig.csv"), row.names = FALSE)

if (UseParallelNow) {
  WorkerCount <- min(GlobalCorePlan$WorkerCount, nrow(TaskTable))
  message("Running in parallel with ", WorkerCount, " concurrent datasets.")
  
  ClusterObject <- parallel::makeCluster(WorkerCount, type = "PSOCK")
  on.exit(parallel::stopCluster(ClusterObject), add = TRUE)
  parallel::clusterSetRNGStream(ClusterObject)
  
  parallel::clusterEvalQ(
    ClusterObject,
    {
      library(cmdstanr)
      library(dplyr)
      library(posterior)
      library(mvtnorm)
      NULL
    }
  )
  
  ExportNames <- setdiff(
    ls(),
    c("ClusterObject", "MainModelList", "ResultList", "TaskList")
  )
  
  parallel::clusterExport(
    ClusterObject,
    varlist = ExportNames,
    envir = environment()
  )
  
  parallel::clusterEvalQ(
    ClusterObject,
    {
      WorkerModelList <- list(
        MixedBoundary = cmdstan_model(
          stan_file = ModelFilesList$MixedBoundary$StanFile,
          exe_file = ModelFilesList$MixedBoundary$ExeFile,
          compile = FALSE,
          quiet = TRUE
        ),
        GenericGaussian = cmdstan_model(
          stan_file = ModelFilesList$GenericGaussian$StanFile,
          exe_file = ModelFilesList$GenericGaussian$ExeFile,
          compile = FALSE,
          quiet = TRUE
        )
      )
      NULL
    }
  )
  
  pbapply::pboptions(type = "timer")
  
  ResultList <- pbapply::pblapply(
    X = TaskList,
    FUN = function(TaskRow) {
      SafeRunOneSimulationTaskUnified(
        TaskRow = TaskRow,
        InputObjectList = InputObjectList,
        ModelObjectList = WorkerModelList
      )
    },
    cl = ClusterObject
  )
} else {
  message("Running sequentially.")
  
  ResultList <- lapply(
    TaskList,
    function(TaskRow) {
      message(
        "Starting ",
        TaskRow$InputId,
        " | ",
        TaskRow$Scenario,
        " | simulation ",
        TaskRow$SimulationId
      )
      
      SafeRunOneSimulationTaskUnified(
        TaskRow = TaskRow,
        InputObjectList = InputObjectList,
        ModelObjectList = MainModelList
      )
    }
  )
}

# Output assembly --------------------------------------------------------------

SimulationStatus <- BindTaskElement(ResultList, "SimulationStatus")
MissingnessSummary <- BindTaskElement(ResultList, "MissingSummary")
Study1AlphaRecovery <- BindTaskElement(ResultList, "Study1AlphaRecovery")
Study1DeltaRecovery <- BindTaskElement(ResultList, "Study1DeltaRecovery")
Study1SigmaRecovery <- BindTaskElement(ResultList, "Study1SigmaRecovery")
Study1BoundaryRecovery <- BindTaskElement(ResultList, "Study1BoundaryRecovery")
Study2ObservedMeanRecovery <- BindTaskElement(ResultList, "Study2ObservedMeanRecovery")
Study2ContrastRecovery <- BindTaskElement(ResultList, "Study2ContrastRecovery")
Study2BoundaryRecovery <- BindTaskElement(ResultList, "Study2BoundaryRecovery")
Study2SupportViolation <- BindTaskElement(ResultList, "Study2SupportViolation")
RbmiObservedMeanRecovery <- BindTaskElement(ResultList, "RbmiObservedMeanRecovery")
RbmiContrastRecovery <- BindTaskElement(ResultList, "RbmiContrastRecovery")
FitDiagnostics <- BindTaskElement(ResultList, "FitDiagnostics")

ModelSimulationSummary <- CreateModelSimulationSummary(
  SimulationStatus = SimulationStatus,
  FitDiagnostics = FitDiagnostics
)

Study1AlphaSummary <- SummariseStudy1VectorRecovery(Study1AlphaRecovery)
Study1DeltaSummary <- SummariseStudy1VectorRecovery(Study1DeltaRecovery)
Study1SigmaSummary <- SummariseStudy1SigmaRecovery(Study1SigmaRecovery)
Study1BoundarySummary <- SummariseStudy1BoundaryRecovery(Study1BoundaryRecovery)

Study2ObservedMeanSummary <- SummariseStudy2TargetRecovery(
  RecoveryTable = Study2ObservedMeanRecovery,
  GroupVars = c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "Treatment", "Visit")
)

Study2ContrastSummary <- SummariseStudy2TargetRecovery(
  RecoveryTable = Study2ContrastRecovery,
  GroupVars = c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "Visit")
)

Study2BoundarySummary <- SummariseStudy2BoundaryRecovery(Study2BoundaryRecovery)
Study2SupportViolationSummary <- SummariseStudy2SupportViolations(Study2SupportViolation)
MissingnessByScenario <- SummariseMissingness(MissingnessSummary)

RbmiObservedMeanSummary <- SummariseStudy2TargetRecovery(
  RecoveryTable = RbmiObservedMeanRecovery,
  GroupVars = c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "SensitivityRule", "Treatment", "Visit")
)

RbmiContrastSummary <- SummariseStudy2TargetRecovery(
  RecoveryTable = RbmiContrastRecovery,
  GroupVars = c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "SensitivityRule", "Visit")
)

RbmiFinalVisitContrastRecovery <- if (nrow(RbmiContrastRecovery) == 0) {
  data.frame()
} else {
  RbmiContrastRecovery %>%
    filter(Visit == 5L)
}

RbmiFinalVisitContrastSummary <- SummariseStudy2TargetRecovery(
  RecoveryTable = RbmiFinalVisitContrastRecovery,
  GroupVars = c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "SensitivityRule", "Visit")
)

SimulationStatus <- ApplyCanonicalOrdering(SimulationStatus)
FitDiagnostics <- ApplyCanonicalOrdering(FitDiagnostics)
ModelSimulationSummary <- ApplyCanonicalOrdering(ModelSimulationSummary)
Study1AlphaRecovery <- ApplyCanonicalOrdering(Study1AlphaRecovery)
Study1AlphaSummary <- ApplyCanonicalOrdering(Study1AlphaSummary)
Study1DeltaRecovery <- ApplyCanonicalOrdering(Study1DeltaRecovery)
Study1DeltaSummary <- ApplyCanonicalOrdering(Study1DeltaSummary)
Study1SigmaRecovery <- ApplyCanonicalOrdering(Study1SigmaRecovery)
Study1SigmaSummary <- ApplyCanonicalOrdering(Study1SigmaSummary)
Study1BoundaryRecovery <- ApplyCanonicalOrdering(Study1BoundaryRecovery)
Study1BoundarySummary <- ApplyCanonicalOrdering(Study1BoundarySummary)
Study2ObservedMeanRecovery <- ApplyCanonicalOrdering(Study2ObservedMeanRecovery)
Study2ObservedMeanSummary <- ApplyCanonicalOrdering(Study2ObservedMeanSummary)
Study2ContrastRecovery <- ApplyCanonicalOrdering(Study2ContrastRecovery)
Study2ContrastSummary <- ApplyCanonicalOrdering(Study2ContrastSummary)
Study2BoundaryRecovery <- ApplyCanonicalOrdering(Study2BoundaryRecovery)
Study2BoundarySummary <- ApplyCanonicalOrdering(Study2BoundarySummary)
Study2SupportViolation <- ApplyCanonicalOrdering(Study2SupportViolation)
Study2SupportViolationSummary <- ApplyCanonicalOrdering(Study2SupportViolationSummary)
RbmiObservedMeanRecovery <- ApplyCanonicalOrdering(RbmiObservedMeanRecovery)
RbmiObservedMeanSummary <- ApplyCanonicalOrdering(RbmiObservedMeanSummary)
RbmiContrastRecovery <- ApplyCanonicalOrdering(RbmiContrastRecovery)
RbmiContrastSummary <- ApplyCanonicalOrdering(RbmiContrastSummary)
RbmiFinalVisitContrastRecovery <- ApplyCanonicalOrdering(RbmiFinalVisitContrastRecovery)
RbmiFinalVisitContrastSummary <- ApplyCanonicalOrdering(RbmiFinalVisitContrastSummary)
MissingnessSummary <- ApplyCanonicalOrdering(MissingnessSummary)
MissingnessByScenario <- ApplyCanonicalOrdering(MissingnessByScenario)

FailureSummary <- BuildFailureSummary(SimulationStatus)

write.csv(SimulationStatus, file = file.path(OutputDir, "SimulationStatus.csv"), row.names = FALSE)
write.csv(FailureSummary, file = file.path(OutputDir, "FailureSummary.csv"), row.names = FALSE)
write.csv(FitDiagnostics, file = file.path(OutputDir, "FitDiagnostics.csv"), row.names = FALSE)
write.csv(ModelSimulationSummary, file = file.path(OutputDir, "ModelSimulationSummary.csv"), row.names = FALSE)
write.csv(MissingnessByScenario, file = file.path(OutputDir, "MissingnessSummaryByScenario.csv"), row.names = FALSE)

write.csv(Study1AlphaSummary, file = file.path(OutputDir, "Study1AlphaRecoverySummary.csv"), row.names = FALSE)
write.csv(Study1DeltaSummary, file = file.path(OutputDir, "Study1DeltaRecoverySummary.csv"), row.names = FALSE)
write.csv(Study1SigmaSummary, file = file.path(OutputDir, "Study1SigmaRecoverySummary.csv"), row.names = FALSE)
write.csv(Study1BoundarySummary, file = file.path(OutputDir, "Study1BoundaryRecoverySummary.csv"), row.names = FALSE)

write.csv(Study2ObservedMeanSummary, file = file.path(OutputDir, "Study2ObservedMeanRecoverySummary.csv"), row.names = FALSE)
write.csv(Study2ContrastSummary, file = file.path(OutputDir, "Study2ContrastRecoverySummary.csv"), row.names = FALSE)
write.csv(Study2BoundarySummary, file = file.path(OutputDir, "Study2BoundaryRecoverySummary.csv"), row.names = FALSE)
write.csv(Study2SupportViolationSummary, file = file.path(OutputDir, "Study2SupportViolationSummary.csv"), row.names = FALSE)

write.csv(RbmiObservedMeanSummary, file = file.path(OutputDir, "RbmiObservedMeanRecoverySummary.csv"), row.names = FALSE)
write.csv(RbmiContrastSummary, file = file.path(OutputDir, "RbmiContrastRecoverySummary.csv"), row.names = FALSE)
write.csv(RbmiFinalVisitContrastSummary, file = file.path(OutputDir, "RbmiFinalVisitContrastRecoverySummary.csv"), row.names = FALSE)

if (isTRUE(WriteRawTables)) {
  write.csv(MissingnessSummary, file = file.path(OutputDir, "MissingnessSummaryRaw.csv"), row.names = FALSE)
  write.csv(Study1AlphaRecovery, file = file.path(OutputDir, "Study1AlphaRecoveryRaw.csv"), row.names = FALSE)
  write.csv(Study1DeltaRecovery, file = file.path(OutputDir, "Study1DeltaRecoveryRaw.csv"), row.names = FALSE)
  write.csv(Study1SigmaRecovery, file = file.path(OutputDir, "Study1SigmaRecoveryRaw.csv"), row.names = FALSE)
  write.csv(Study1BoundaryRecovery, file = file.path(OutputDir, "Study1BoundaryRecoveryRaw.csv"), row.names = FALSE)
  write.csv(Study2ObservedMeanRecovery, file = file.path(OutputDir, "Study2ObservedMeanRecoveryRaw.csv"), row.names = FALSE)
  write.csv(Study2ContrastRecovery, file = file.path(OutputDir, "Study2ContrastRecoveryRaw.csv"), row.names = FALSE)
  write.csv(Study2BoundaryRecovery, file = file.path(OutputDir, "Study2BoundaryRecoveryRaw.csv"), row.names = FALSE)
  write.csv(Study2SupportViolation, file = file.path(OutputDir, "Study2SupportViolationRaw.csv"), row.names = FALSE)
  write.csv(RbmiObservedMeanRecovery, file = file.path(OutputDir, "RbmiObservedMeanRecoveryRaw.csv"), row.names = FALSE)
  write.csv(RbmiContrastRecovery, file = file.path(OutputDir, "RbmiContrastRecoveryRaw.csv"), row.names = FALSE)
  write.csv(RbmiFinalVisitContrastRecovery, file = file.path(OutputDir, "RbmiFinalVisitContrastRecoveryRaw.csv"), row.names = FALSE)
}

cat("\nExecution configuration:\n")
print(ExecutionConfig)

cat("\nInput configuration table:\n")
print(InputConfigTable)

cat("\nScenario input table:\n")
print(ScenarioInputTable)

cat("\nModel simulation summary:\n")
print(ModelSimulationSummary)

cat("\nStudy 1 alpha recovery summary:\n")
print(Study1AlphaSummary)

cat("\nStudy 1 delta recovery summary:\n")
print(Study1DeltaSummary)

cat("\nStudy 1 sigma recovery summary:\n")
print(Study1SigmaSummary)

cat("\nStudy 1 boundary recovery summary:\n")
print(Study1BoundarySummary)

cat("\nStudy 2 observed mean recovery summary:\n")
print(Study2ObservedMeanSummary)

cat("\nStudy 2 contrast recovery summary:\n")
print(Study2ContrastSummary)

cat("\nStudy 2 boundary recovery summary:\n")
print(Study2BoundarySummary)

cat("\nStudy 2 support violation summary:\n")
print(Study2SupportViolationSummary)

cat("\nRBMI observed mean recovery summary:\n")
print(RbmiObservedMeanSummary)

cat("\nRBMI contrast recovery summary:\n")
print(RbmiContrastSummary)

cat("\nRBMI final-visit contrast recovery summary:\n")
print(RbmiFinalVisitContrastSummary)

cat("\nMissingness summary by scenario:\n")
print(MissingnessByScenario)

if (nrow(FailureSummary) > 0) {
  cat("\nFailure summary:\n")
  print(FailureSummary)
  warning("One or more model fits failed. Inspect FailureSummary.csv in the output directory.")
}

if (nrow(SimulationStatus) > 0 && all(!SimulationStatus$Success)) {
  stop("All model fits failed. Inspect FailureSummary.csv in the output directory.")
}

cat("\nAll outputs written to:", normalizePath(OutputDir), "\n")