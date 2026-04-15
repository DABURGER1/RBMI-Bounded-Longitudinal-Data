library(dplyr)
library(readr)
library(tidyr)
library(xtable)

MasterStudyName <- "IntegratedStudy5Study6"
BaseDir <- getwd()

SafeMean <- function(X) {
  X <- X[is.finite(X)]
  
  if (length(X) == 0) {
    return(NA_real_)
  }
  
  mean(X)
}

SafeMax <- function(X) {
  X <- X[is.finite(X)]
  
  if (length(X) == 0) {
    return(NA_real_)
  }
  
  max(X)
}

SafeSd <- function(X) {
  X <- X[is.finite(X)]
  
  if (length(X) <= 1) {
    return(NA_real_)
  }
  
  sd(X)
}

GetExistingCols <- function(DataObj, ColNames) {
  intersect(ColNames, names(DataObj))
}

ApplyCanonicalOrdering <- function(DataObj) {
  if (is.null(DataObj) || nrow(DataObj) == 0) {
    return(DataObj)
  }
  
  SortCols <- GetExistingCols(
    DataObj,
    c(
      "StudyKind",
      "InputId",
      "ScenarioSet",
      "Scenario",
      "Model",
      "SensitivityRule",
      "Treatment",
      "Visit",
      "Parameter",
      "Index",
      "Simulation",
      "RunId"
    )
  )
  
  if (length(SortCols) == 0) {
    return(DataObj)
  }
  
  DataObj %>%
    arrange(across(all_of(SortCols)))
}

NormalizeForComparison <- function(DataObj, KeepCols) {
  ExistingCols <- GetExistingCols(DataObj, KeepCols)
  
  if (length(ExistingCols) == 0) {
    return(data.frame())
  }
  
  OutputObj <- DataObj[, ExistingCols, drop = FALSE]
  OutputObj[] <- lapply(
    OutputObj,
    function(X) {
      X <- as.character(X)
      X[is.na(X)] <- "NA"
      X
    }
  )
  
  OutputObj %>%
    arrange(across(all_of(names(OutputObj))))
}

FindRunDirs <- function(BaseDir, MasterStudyName) {
  Pattern <- paste0("^", MasterStudyName, "_\\d{8}_\\d{6}$")
  CandidateDirs <- list.dirs(BaseDir, recursive = FALSE, full.names = TRUE)
  RunDirs <- CandidateDirs[grepl(Pattern, basename(CandidateDirs))]
  sort(RunDirs)
}

CheckCompatibleDesign <- function(RunDirs) {
  InputCols <- c(
    "StudyKind",
    "InputId",
    "ScenarioSet",
    "NSubjects",
    "TVisits",
    "ScoreStep",
    "LowerBound",
    "UpperBound",
    "AdaptDelta",
    "MaxTreedepth",
    "HermiteNodes",
    "ModelNames"
  )
  
  ScenarioCols <- c(
    "InputId",
    "ScenarioSet",
    "Scenario",
    "ControlLowerProb",
    "ControlUpperProb",
    "StandardizedShift",
    "DropoutHazardByVisit",
    "IntermittentMissingProbByVisit",
    "TailDropoutHazardByVisit",
    "TruthRule",
    "TruthOmega",
    "Rho"
  )
  
  InputTables <- lapply(
    RunDirs,
    function(RunDir) {
      read_csv(file.path(RunDir, "InputConfigTable.csv"), show_col_types = FALSE)
    }
  )
  
  ScenarioTables <- lapply(
    RunDirs,
    function(RunDir) {
      read_csv(file.path(RunDir, "ScenarioInputTable.csv"), show_col_types = FALSE)
    }
  )
  
  ReferenceInput <- NormalizeForComparison(InputTables[[1]], InputCols)
  ReferenceScenario <- NormalizeForComparison(ScenarioTables[[1]], ScenarioCols)
  
  for (I in seq_along(RunDirs)) {
    CurrentInput <- NormalizeForComparison(InputTables[[I]], InputCols)
    CurrentScenario <- NormalizeForComparison(ScenarioTables[[I]], ScenarioCols)
    
    if (!identical(ReferenceInput, CurrentInput)) {
      stop(paste("InputConfigTable design mismatch for run:", basename(RunDirs[I])))
    }
    
    if (!identical(ReferenceScenario, CurrentScenario)) {
      stop(paste("ScenarioInputTable design mismatch for run:", basename(RunDirs[I])))
    }
  }
  
  invisible(TRUE)
}

ReadTaggedCsv <- function(RunDir, FileName) {
  DataObj <- read_csv(file.path(RunDir, FileName), show_col_types = FALSE)
  DataObj$RunId <- basename(RunDir)
  DataObj$RunDir <- normalizePath(RunDir, winslash = "/", mustWork = FALSE)
  DataObj
}

PoolRawFile <- function(RunDirs, FileName) {
  ExistingRunDirs <- RunDirs[file.exists(file.path(RunDirs, FileName))]
  
  if (length(ExistingRunDirs) == 0) {
    return(data.frame())
  }
  
  bind_rows(
    lapply(
      ExistingRunDirs,
      function(RunDir) {
        ReadTaggedCsv(RunDir, FileName)
      }
    )
  )
}

BuildFailureSummary <- function(SimulationStatus) {
  if (nrow(SimulationStatus) == 0 || !("Success" %in% names(SimulationStatus))) {
    return(data.frame())
  }
  
  GroupVars <- GetExistingCols(
    SimulationStatus,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "ErrorMessage")
  )
  
  if (length(GroupVars) == 0) {
    return(data.frame())
  }
  
  SimulationStatus %>%
    filter(!Success) %>%
    group_by(across(all_of(GroupVars))) %>%
    summarise(
      FailureCount = n(),
      .groups = "drop"
    ) %>%
    ApplyCanonicalOrdering()
}

CreateModelSimulationSummary <- function(SimulationStatus, FitDiagnostics) {
  if (nrow(SimulationStatus) == 0) {
    return(data.frame())
  }
  
  StatusGroupVars <- GetExistingCols(
    SimulationStatus,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model")
  )
  
  StatusSummary <- SimulationStatus %>%
    group_by(across(all_of(StatusGroupVars))) %>%
    summarise(
      NSim = n(),
      NSuccess = if ("Success" %in% names(cur_data())) sum(Success, na.rm = TRUE) else NA_integer_,
      FailureCount = if ("Success" %in% names(cur_data())) sum(!Success, na.rm = TRUE) else NA_integer_,
      MeanControlCount = if ("ControlCount" %in% names(cur_data())) SafeMean(ControlCount[Success]) else NA_real_,
      MeanTreatmentCount = if ("TreatmentCount" %in% names(cur_data())) SafeMean(TreatmentCount[Success]) else NA_real_,
      MeanLowerObserved = if ("LowerObserved" %in% names(cur_data())) SafeMean(LowerObserved[Success]) else NA_real_,
      MeanUpperObserved = if ("UpperObserved" %in% names(cur_data())) SafeMean(UpperObserved[Success]) else NA_real_,
      .groups = "drop"
    )
  
  if (nrow(FitDiagnostics) == 0) {
    return(ApplyCanonicalOrdering(StatusSummary))
  }
  
  FitGroupVars <- GetExistingCols(
    FitDiagnostics,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model")
  )
  
  FitSummary <- FitDiagnostics %>%
    group_by(across(all_of(FitGroupVars))) %>%
    summarise(
      MeanMaxRhat = if ("MaxRhat" %in% names(cur_data())) SafeMean(MaxRhat) else NA_real_,
      MaxMaxRhat = if ("MaxRhat" %in% names(cur_data())) SafeMax(MaxRhat) else NA_real_,
      MeanMinBulkEss = if ("MinBulkEss" %in% names(cur_data())) SafeMean(MinBulkEss) else NA_real_,
      MeanMinTailEss = if ("MinTailEss" %in% names(cur_data())) SafeMean(MinTailEss) else NA_real_,
      MeanDivergentCount = if ("DivergentCount" %in% names(cur_data())) SafeMean(DivergentCount) else NA_real_,
      MaxDivergentCount = if ("DivergentCount" %in% names(cur_data())) SafeMax(DivergentCount) else NA_real_,
      .groups = "drop"
    )
  
  left_join(
    StatusSummary,
    FitSummary,
    by = intersect(names(StatusSummary), names(FitSummary))
  ) %>%
    ApplyCanonicalOrdering()
}

SummariseStudy1VectorRecovery <- function(RecoveryTable) {
  if (nrow(RecoveryTable) == 0) {
    return(data.frame())
  }
  
  GroupVars <- GetExistingCols(
    RecoveryTable,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Parameter", "Index")
  )
  
  RecoveryTable %>%
    group_by(across(all_of(GroupVars))) %>%
    summarise(
      NReplicates = n(),
      TrueValue = mean(TrueValue, na.rm = TRUE),
      MeanEstimate = mean(PosteriorMean, na.rm = TRUE),
      MeanBias = mean(Bias, na.rm = TRUE),
      EmpiricalSd = SafeSd(PosteriorMean),
      Rmse = sqrt(mean(Bias^2, na.rm = TRUE)),
      MeanPosteriorSd = mean(PosteriorSd, na.rm = TRUE),
      Coverage95 = mean(Covered95, na.rm = TRUE),
      MeanRhat = if ("Rhat" %in% names(cur_data())) SafeMean(Rhat) else NA_real_,
      MaxRhat = if ("Rhat" %in% names(cur_data())) SafeMax(Rhat) else NA_real_,
      .groups = "drop"
    ) %>%
    ApplyCanonicalOrdering()
}

SummariseStudy1SigmaRecovery <- function(SigmaRecovery) {
  if (nrow(SigmaRecovery) == 0) {
    return(data.frame())
  }
  
  GroupVars <- GetExistingCols(
    SigmaRecovery,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario")
  )
  
  SigmaRecovery %>%
    group_by(across(all_of(GroupVars))) %>%
    summarise(
      NReplicates = n(),
      MeanFrobeniusError = mean(FrobeniusError, na.rm = TRUE),
      MeanDiagonalBias = mean(MeanDiagonalBias, na.rm = TRUE),
      MeanMaxAbsoluteSigmaError = mean(MaxAbsoluteSigmaError, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    ApplyCanonicalOrdering()
}

SummariseStudy1BoundaryRecovery <- function(BoundaryTable) {
  if (nrow(BoundaryTable) == 0) {
    return(data.frame())
  }
  
  GroupVars <- GetExistingCols(
    BoundaryTable,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Treatment", "Visit")
  )
  
  BoundaryTable %>%
    group_by(across(all_of(GroupVars))) %>%
    summarise(
      NReplicates = n(),
      TrueLowerProb = mean(TrueLowerProb, na.rm = TRUE),
      MeanEstimatedLowerProb = mean(MeanEstimatedLowerProb, na.rm = TRUE),
      MeanLowerBias = mean(LowerBias, na.rm = TRUE),
      CoverageLower95 = mean(CoveredLower95, na.rm = TRUE),
      TrueUpperProb = mean(TrueUpperProb, na.rm = TRUE),
      MeanEstimatedUpperProb = mean(MeanEstimatedUpperProb, na.rm = TRUE),
      MeanUpperBias = mean(UpperBias, na.rm = TRUE),
      CoverageUpper95 = mean(CoveredUpper95, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    ApplyCanonicalOrdering()
}

SummariseStudy2TargetRecovery <- function(RecoveryTable, GroupVars) {
  if (nrow(RecoveryTable) == 0) {
    return(data.frame())
  }
  
  GroupVars <- GetExistingCols(RecoveryTable, GroupVars)
  
  RecoveryTable %>%
    group_by(across(all_of(GroupVars))) %>%
    summarise(
      NReplicates = n(),
      TrueValue = mean(TrueValue, na.rm = TRUE),
      MeanEstimate = mean(PosteriorMean, na.rm = TRUE),
      MeanBias = mean(Bias, na.rm = TRUE),
      EmpiricalSd = SafeSd(PosteriorMean),
      Rmse = sqrt(mean(Bias^2, na.rm = TRUE)),
      MeanPosteriorSd = mean(PosteriorSd, na.rm = TRUE),
      Coverage95 = mean(Covered95, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    ApplyCanonicalOrdering()
}

SummariseStudy2BoundaryRecovery <- function(BoundaryTable) {
  if (nrow(BoundaryTable) == 0) {
    return(data.frame())
  }
  
  GroupVars <- GetExistingCols(
    BoundaryTable,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "Treatment", "Visit")
  )
  
  BoundaryTable %>%
    group_by(across(all_of(GroupVars))) %>%
    summarise(
      NReplicates = n(),
      TrueLowerProb = mean(TrueLowerProb, na.rm = TRUE),
      MeanEstimatedLowerProb = mean(MeanEstimatedLowerProb, na.rm = TRUE),
      MeanLowerBias = mean(LowerBias, na.rm = TRUE),
      CoverageLower95 = mean(CoveredLower95, na.rm = TRUE),
      TrueUpperProb = mean(TrueUpperProb, na.rm = TRUE),
      MeanEstimatedUpperProb = mean(MeanEstimatedUpperProb, na.rm = TRUE),
      MeanUpperBias = mean(UpperBias, na.rm = TRUE),
      CoverageUpper95 = mean(CoveredUpper95, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    ApplyCanonicalOrdering()
}

SummariseStudy2SupportViolations <- function(SupportTable) {
  if (nrow(SupportTable) == 0) {
    return(data.frame())
  }
  
  GroupVars <- GetExistingCols(
    SupportTable,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "Treatment", "Visit")
  )
  
  SupportTable %>%
    group_by(across(all_of(GroupVars))) %>%
    summarise(
      NReplicates = n(),
      MeanLowerViolationProb = mean(MeanLowerViolationProb, na.rm = TRUE),
      MeanUpperViolationProb = mean(MeanUpperViolationProb, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    ApplyCanonicalOrdering()
}

SummariseMissingness <- function(MissingnessSummary) {
  if (nrow(MissingnessSummary) == 0) {
    return(data.frame())
  }
  
  InnerGroupVars <- GetExistingCols(
    MissingnessSummary,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Simulation", "RunId", "Visit")
  )
  
  OuterGroupVars <- GetExistingCols(
    MissingnessSummary,
    c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Visit")
  )
  
  MissingnessSummary %>%
    group_by(across(all_of(InnerGroupVars))) %>%
    summarise(
      MissingCount = mean(MissingCount, na.rm = TRUE),
      MissingProportion = mean(MissingProportion, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(across(all_of(OuterGroupVars))) %>%
    summarise(
      NReplicates = n(),
      MeanMissingCount = mean(MissingCount, na.rm = TRUE),
      MeanMissingProportion = mean(MissingProportion, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    ApplyCanonicalOrdering()
}

RunDirs <- FindRunDirs(BaseDir = BaseDir, MasterStudyName = MasterStudyName)

if (length(RunDirs) == 0) {
  stop("No matching run folders were found.")
}

CheckCompatibleDesign(RunDirs)

PooledDir <- file.path(BaseDir, paste0(MasterStudyName, "_Pooled"))
dir.create(PooledDir, recursive = TRUE, showWarnings = FALSE)

RunManifest <- data.frame(
  RunId = basename(RunDirs),
  RunDir = normalizePath(RunDirs, winslash = "/", mustWork = FALSE),
  stringsAsFactors = FALSE
)

write_csv(RunManifest, file.path(PooledDir, "RunManifest.csv"))

SimulationStatus <- PoolRawFile(RunDirs, "SimulationStatus.csv")
FitDiagnostics <- PoolRawFile(RunDirs, "FitDiagnostics.csv")
MissingnessSummary <- PoolRawFile(RunDirs, "MissingnessSummaryRaw.csv")

Study1AlphaRecovery <- PoolRawFile(RunDirs, "Study1AlphaRecoveryRaw.csv")
Study1DeltaRecovery <- PoolRawFile(RunDirs, "Study1DeltaRecoveryRaw.csv")
Study1SigmaRecovery <- PoolRawFile(RunDirs, "Study1SigmaRecoveryRaw.csv")
Study1BoundaryRecovery <- PoolRawFile(RunDirs, "Study1BoundaryRecoveryRaw.csv")

Study2ObservedMeanRecovery <- PoolRawFile(RunDirs, "Study2ObservedMeanRecoveryRaw.csv")
Study2ContrastRecovery <- PoolRawFile(RunDirs, "Study2ContrastRecoveryRaw.csv")
Study2BoundaryRecovery <- PoolRawFile(RunDirs, "Study2BoundaryRecoveryRaw.csv")
Study2SupportViolation <- PoolRawFile(RunDirs, "Study2SupportViolationRaw.csv")

RbmiObservedMeanRecovery <- PoolRawFile(RunDirs, "RbmiObservedMeanRecoveryRaw.csv")
RbmiContrastRecovery <- PoolRawFile(RunDirs, "RbmiContrastRecoveryRaw.csv")

RbmiFinalVisitContrastRecovery <- if (nrow(RbmiContrastRecovery) == 0) {
  data.frame()
} else {
  MaxVisit <- max(RbmiContrastRecovery$Visit, na.rm = TRUE)
  
  RbmiContrastRecovery %>%
    filter(Visit == MaxVisit)
}

FailureSummary <- BuildFailureSummary(SimulationStatus)
ModelSimulationSummary <- CreateModelSimulationSummary(
  SimulationStatus = SimulationStatus,
  FitDiagnostics = FitDiagnostics
)

MissingnessByScenario <- SummariseMissingness(MissingnessSummary)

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

RbmiObservedMeanSummary <- SummariseStudy2TargetRecovery(
  RecoveryTable = RbmiObservedMeanRecovery,
  GroupVars = c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "SensitivityRule", "Treatment", "Visit")
)

RbmiContrastSummary <- SummariseStudy2TargetRecovery(
  RecoveryTable = RbmiContrastRecovery,
  GroupVars = c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "SensitivityRule", "Visit")
)

RbmiFinalVisitContrastSummary <- SummariseStudy2TargetRecovery(
  RecoveryTable = RbmiFinalVisitContrastRecovery,
  GroupVars = c("StudyKind", "InputId", "ScenarioSet", "Scenario", "Model", "SensitivityRule", "Visit")
)

SimulationStatus <- ApplyCanonicalOrdering(SimulationStatus)
FitDiagnostics <- ApplyCanonicalOrdering(FitDiagnostics)
FailureSummary <- ApplyCanonicalOrdering(FailureSummary)
ModelSimulationSummary <- ApplyCanonicalOrdering(ModelSimulationSummary)
MissingnessSummary <- ApplyCanonicalOrdering(MissingnessSummary)
MissingnessByScenario <- ApplyCanonicalOrdering(MissingnessByScenario)

Study1AlphaRecovery <- ApplyCanonicalOrdering(Study1AlphaRecovery)
Study1DeltaRecovery <- ApplyCanonicalOrdering(Study1DeltaRecovery)
Study1SigmaRecovery <- ApplyCanonicalOrdering(Study1SigmaRecovery)
Study1BoundaryRecovery <- ApplyCanonicalOrdering(Study1BoundaryRecovery)

Study2ObservedMeanRecovery <- ApplyCanonicalOrdering(Study2ObservedMeanRecovery)
Study2ContrastRecovery <- ApplyCanonicalOrdering(Study2ContrastRecovery)
Study2BoundaryRecovery <- ApplyCanonicalOrdering(Study2BoundaryRecovery)
Study2SupportViolation <- ApplyCanonicalOrdering(Study2SupportViolation)

RbmiObservedMeanRecovery <- ApplyCanonicalOrdering(RbmiObservedMeanRecovery)
RbmiContrastRecovery <- ApplyCanonicalOrdering(RbmiContrastRecovery)
RbmiFinalVisitContrastRecovery <- ApplyCanonicalOrdering(RbmiFinalVisitContrastRecovery)

Study1AlphaSummary <- ApplyCanonicalOrdering(Study1AlphaSummary)
Study1DeltaSummary <- ApplyCanonicalOrdering(Study1DeltaSummary)
Study1SigmaSummary <- ApplyCanonicalOrdering(Study1SigmaSummary)
Study1BoundarySummary <- ApplyCanonicalOrdering(Study1BoundarySummary)

Study2ObservedMeanSummary <- ApplyCanonicalOrdering(Study2ObservedMeanSummary)
Study2ContrastSummary <- ApplyCanonicalOrdering(Study2ContrastSummary)
Study2BoundarySummary <- ApplyCanonicalOrdering(Study2BoundarySummary)
Study2SupportViolationSummary <- ApplyCanonicalOrdering(Study2SupportViolationSummary)

RbmiObservedMeanSummary <- ApplyCanonicalOrdering(RbmiObservedMeanSummary)
RbmiContrastSummary <- ApplyCanonicalOrdering(RbmiContrastSummary)
RbmiFinalVisitContrastSummary <- ApplyCanonicalOrdering(RbmiFinalVisitContrastSummary)

write_csv(SimulationStatus, file.path(PooledDir, "SimulationStatus_Pooled.csv"))
write_csv(FailureSummary, file.path(PooledDir, "FailureSummary_Pooled.csv"))
write_csv(FitDiagnostics, file.path(PooledDir, "FitDiagnostics_Pooled.csv"))
write_csv(ModelSimulationSummary, file.path(PooledDir, "ModelSimulationSummary_Pooled.csv"))

write_csv(MissingnessSummary, file.path(PooledDir, "MissingnessSummaryRaw_Pooled.csv"))
write_csv(MissingnessByScenario, file.path(PooledDir, "MissingnessSummaryByScenario_Pooled.csv"))

write_csv(Study1AlphaRecovery, file.path(PooledDir, "Study1AlphaRecoveryRaw_Pooled.csv"))
write_csv(Study1AlphaSummary, file.path(PooledDir, "Study1AlphaRecoverySummary_Pooled.csv"))

write_csv(Study1DeltaRecovery, file.path(PooledDir, "Study1DeltaRecoveryRaw_Pooled.csv"))
write_csv(Study1DeltaSummary, file.path(PooledDir, "Study1DeltaRecoverySummary_Pooled.csv"))

write_csv(Study1SigmaRecovery, file.path(PooledDir, "Study1SigmaRecoveryRaw_Pooled.csv"))
write_csv(Study1SigmaSummary, file.path(PooledDir, "Study1SigmaRecoverySummary_Pooled.csv"))

write_csv(Study1BoundaryRecovery, file.path(PooledDir, "Study1BoundaryRecoveryRaw_Pooled.csv"))
write_csv(Study1BoundarySummary, file.path(PooledDir, "Study1BoundaryRecoverySummary_Pooled.csv"))

write_csv(Study2ObservedMeanRecovery, file.path(PooledDir, "Study2ObservedMeanRecoveryRaw_Pooled.csv"))
write_csv(Study2ObservedMeanSummary, file.path(PooledDir, "Study2ObservedMeanRecoverySummary_Pooled.csv"))

write_csv(Study2ContrastRecovery, file.path(PooledDir, "Study2ContrastRecoveryRaw_Pooled.csv"))
write_csv(Study2ContrastSummary, file.path(PooledDir, "Study2ContrastRecoverySummary_Pooled.csv"))

write_csv(Study2BoundaryRecovery, file.path(PooledDir, "Study2BoundaryRecoveryRaw_Pooled.csv"))
write_csv(Study2BoundarySummary, file.path(PooledDir, "Study2BoundaryRecoverySummary_Pooled.csv"))

write_csv(Study2SupportViolation, file.path(PooledDir, "Study2SupportViolationRaw_Pooled.csv"))
write_csv(Study2SupportViolationSummary, file.path(PooledDir, "Study2SupportViolationSummary_Pooled.csv"))

write_csv(RbmiObservedMeanRecovery, file.path(PooledDir, "RbmiObservedMeanRecoveryRaw_Pooled.csv"))
write_csv(RbmiObservedMeanSummary, file.path(PooledDir, "RbmiObservedMeanRecoverySummary_Pooled.csv"))

write_csv(RbmiContrastRecovery, file.path(PooledDir, "RbmiContrastRecoveryRaw_Pooled.csv"))
write_csv(RbmiContrastSummary, file.path(PooledDir, "RbmiContrastRecoverySummary_Pooled.csv"))

write_csv(RbmiFinalVisitContrastRecovery, file.path(PooledDir, "RbmiFinalVisitContrastRecoveryRaw_Pooled.csv"))
write_csv(RbmiFinalVisitContrastSummary, file.path(PooledDir, "RbmiFinalVisitContrastRecoverySummary_Pooled.csv"))

cat("\nRun folders pooled:\n")
print(RunManifest)

cat("\nPooled RBMI final-visit contrast summary:\n")
print(RbmiFinalVisitContrastSummary)

cat("\nAll pooled outputs written to:\n")
cat(normalizePath(PooledDir), "\n")

PrimaryScenarioOrder <- c(
  "SparseBoundary",
  "ModerateFloor",
  "AggressiveCeiling",
  "AggressiveBothBounds"
)

ModelNameOrder <- c(
  "RawGaussian",
  "ContinuousBounded",
  "MixedBoundary"
)

SensitivityRuleOrder <- c(
  "MAR",
  "WJ2R_50",
  "J2R",
  "CR"
)

SupportLabelOrder <- c(
  "Mod. floor",
  "Two-sided bds"
)

TruthLabelOrder <- c(
  "MAR",
  "WJ2R(0.50)",
  "J2R",
  "CR"
)

NormalizeSortOrder <- function(X) {
  X[is.na(X)] <- 999L
  X
}

RoundForDisplay <- function(X, Digits = 3) {
  Rounded <- round(X, digits = Digits)
  Tolerance <- 0.5 * 10^(-Digits)
  Rounded[is.finite(Rounded) & abs(Rounded) < Tolerance] <- 0
  Rounded
}

FormatFixed <- function(X, Digits = 3) {
  Rounded <- RoundForDisplay(X, Digits = Digits)
  Output <- rep("", length(Rounded))
  Keep <- is.finite(Rounded)
  Output[Keep] <- formatC(Rounded[Keep], format = "f", digits = Digits)
  Output
}

MakePrimaryScenarioLabel <- function(ScenarioValue) {
  dplyr::case_when(
    ScenarioValue == "SparseBoundary" ~ "Sparse bdy",
    ScenarioValue == "ModerateFloor" ~ "Mod. floor",
    ScenarioValue == "AggressiveCeiling" ~ "Agg. ceiling",
    ScenarioValue == "AggressiveBothBounds" ~ "Two-sided bds",
    TRUE ~ ScenarioValue
  )
}

MakeModelLabel <- function(ModelValue) {
  dplyr::case_when(
    ModelValue == "RawGaussian" ~ "Gauss.",
    ModelValue == "ContinuousBounded" ~ "CB",
    ModelValue == "MixedBoundary" ~ "MB",
    TRUE ~ ModelValue
  )
}

MakeTreatmentLabel <- function(TreatmentValue) {
  dplyr::case_when(
    as.character(TreatmentValue) %in% c("0", "Reference") ~ "Ref",
    as.character(TreatmentValue) %in% c("1", "Active") ~ "Act",
    TRUE ~ as.character(TreatmentValue)
  )
}

MakeSensitivityRuleLabel <- function(RuleValue) {
  dplyr::case_when(
    RuleValue == "MAR" ~ "MAR",
    RuleValue %in% c("WJ2R", "WJ2R_50") ~ "WJ2R(0.50)",
    RuleValue == "J2R" ~ "J2R",
    RuleValue == "CR" ~ "CR",
    TRUE ~ RuleValue
  )
}

ExtractRbmiSupportLabel <- function(ScenarioValue) {
  dplyr::case_when(
    grepl("^ModerateFloor", ScenarioValue) ~ "Mod. floor",
    grepl("^AggressiveBothBounds", ScenarioValue) ~ "Two-sided bds",
    TRUE ~ ScenarioValue
  )
}

ExtractRbmiTruthLabel <- function(ScenarioValue) {
  dplyr::case_when(
    grepl("MarTruth$", ScenarioValue) ~ "MAR",
    grepl("J2RTruth$", ScenarioValue) ~ "J2R",
    grepl("CRTruth$", ScenarioValue) ~ "CR",
    grepl("WJ2R50Truth$", ScenarioValue) ~ "WJ2R(0.50)",
    TRUE ~ ScenarioValue
  )
}

MakeSupportStem <- function(SupportLabel) {
  dplyr::case_when(
    SupportLabel == "Mod. floor" ~ "ModerateFloor",
    SupportLabel == "Two-sided bds" ~ "TwoSidedBounds",
    TRUE ~ gsub("[^A-Za-z0-9]", "", SupportLabel)
  )
}

MakeTreatmentStem <- function(TreatmentLabel) {
  dplyr::case_when(
    TreatmentLabel == "Ref" ~ "Reference",
    TreatmentLabel == "Act" ~ "Active",
    TRUE ~ gsub("[^A-Za-z0-9]", "", TreatmentLabel)
  )
}

PreparePrimaryScenarioDisplay <- function(DataObj) {
  DataObj %>%
    mutate(
      ScenarioLabel = MakePrimaryScenarioLabel(Scenario),
      ScenarioSortOrder = NormalizeSortOrder(match(Scenario, PrimaryScenarioOrder))
    )
}

PrepareRbmiScenarioDisplay <- function(DataObj) {
  DataObj %>%
    mutate(
      SupportLabel = ExtractRbmiSupportLabel(Scenario),
      TruthLabel = ExtractRbmiTruthLabel(Scenario),
      SupportSortOrder = NormalizeSortOrder(match(SupportLabel, SupportLabelOrder)),
      TruthSortOrder = NormalizeSortOrder(match(TruthLabel, TruthLabelOrder))
    )
}

BuildIndexedMetricTable <- function(DataObj, RowCols, SortCols, MetricMap, ParameterStem) {
  if (nrow(DataObj) == 0) {
    return(data.frame())
  }
  
  IndexValues <- sort(unique(DataObj$Index))
  LongList <- vector("list", length(MetricMap))
  
  for (IMetric in seq_along(MetricMap)) {
    MetricName <- names(MetricMap)[IMetric]
    MetricLabel <- unname(MetricMap[IMetric])
    
    LongObj <- DataObj[, c(unique(c(RowCols, SortCols)), "Index", MetricName), drop = FALSE]
    names(LongObj)[names(LongObj) == MetricName] <- "Value"
    LongObj$MetricLabel <- MetricLabel
    LongObj$MetricOrder <- IMetric
    LongList[[IMetric]] <- LongObj
  }
  
  LongObj <- bind_rows(LongList)
  
  ColumnOrder <- unlist(
    lapply(
      IndexValues,
      function(IndexValue) {
        paste0(ParameterStem, "_{", IndexValue, "}$ ", unname(MetricMap))
      }
    ),
    use.names = FALSE
  )
  
  LongObj$IndexMetric <- factor(
    paste0(ParameterStem, "_{", LongObj$Index, "}$ ", LongObj$MetricLabel),
    levels = ColumnOrder
  )
  
  KeyCols <- unique(c(RowCols, SortCols))
  
  WideObj <- LongObj %>%
    arrange(across(all_of(c(SortCols, "Index", "MetricOrder")))) %>%
    select(all_of(KeyCols), IndexMetric, Value) %>%
    distinct() %>%
    pivot_wider(names_from = IndexMetric, values_from = Value)
  
  if (length(SortCols) > 0) {
    WideObj <- WideObj %>%
      arrange(across(all_of(SortCols)))
  }
  
  KeepCols <- c(RowCols, intersect(ColumnOrder, names(WideObj)))
  WideObj[, KeepCols, drop = FALSE]
}

BuildVisitMetricTable <- function(DataObj, RowCols, SortCols, MetricMap) {
  if (nrow(DataObj) == 0) {
    return(data.frame())
  }
  
  VisitValues <- sort(unique(DataObj$Visit))
  LongList <- vector("list", length(MetricMap))
  
  for (IMetric in seq_along(MetricMap)) {
    MetricName <- names(MetricMap)[IMetric]
    MetricLabel <- unname(MetricMap[IMetric])
    
    LongObj <- DataObj[, c(unique(c(RowCols, SortCols)), "Visit", MetricName), drop = FALSE]
    names(LongObj)[names(LongObj) == MetricName] <- "Value"
    LongObj$MetricLabel <- MetricLabel
    LongObj$MetricOrder <- IMetric
    LongList[[IMetric]] <- LongObj
  }
  
  LongObj <- bind_rows(LongList)
  
  ColumnOrder <- unlist(
    lapply(
      VisitValues,
      function(VisitValue) {
        paste0("V", VisitValue, " ", unname(MetricMap))
      }
    ),
    use.names = FALSE
  )
  
  LongObj$VisitMetric <- factor(
    paste0("V", LongObj$Visit, " ", LongObj$MetricLabel),
    levels = ColumnOrder
  )
  
  KeyCols <- unique(c(RowCols, SortCols))
  
  WideObj <- LongObj %>%
    arrange(across(all_of(c(SortCols, "Visit", "MetricOrder")))) %>%
    select(all_of(KeyCols), VisitMetric, Value) %>%
    distinct() %>%
    pivot_wider(names_from = VisitMetric, values_from = Value)
  
  if (length(SortCols) > 0) {
    WideObj <- WideObj %>%
      arrange(across(all_of(SortCols)))
  }
  
  KeepCols <- c(RowCols, intersect(ColumnOrder, names(WideObj)))
  WideObj[, KeepCols, drop = FALSE]
}

BuildRuleMetricTable <- function(DataObj, RowCols, SortCols, MetricMap, RuleOrder = SensitivityRuleOrder) {
  if (nrow(DataObj) == 0) {
    return(data.frame())
  }
  
  RuleValues <- RuleOrder[RuleOrder %in% unique(DataObj$SensitivityRule)]
  RuleLabels <- vapply(RuleValues, MakeSensitivityRuleLabel, character(1))
  LongList <- vector("list", length(MetricMap))
  
  for (IMetric in seq_along(MetricMap)) {
    MetricName <- names(MetricMap)[IMetric]
    MetricLabel <- unname(MetricMap[IMetric])
    LongObj <- DataObj[, c(unique(c(RowCols, SortCols)), "SensitivityRule", MetricName), drop = FALSE]
    names(LongObj)[names(LongObj) == MetricName] <- "Value"
    LongObj$MetricLabel <- MetricLabel
    LongObj$MetricOrder <- IMetric
    LongObj$RuleLabel <- vapply(LongObj$SensitivityRule, MakeSensitivityRuleLabel, character(1))
    LongList[[IMetric]] <- LongObj
  }
  
  LongObj <- bind_rows(LongList)
  ColumnOrder <- unlist(
    lapply(
      RuleLabels,
      function(RuleLabel) {
        paste0(RuleLabel, " ", unname(MetricMap))
      }
    ),
    use.names = FALSE
  )
  LongObj$RuleMetric <- factor(
    paste0(LongObj$RuleLabel, " ", LongObj$MetricLabel),
    levels = ColumnOrder
  )
  
  KeyCols <- unique(c(RowCols, SortCols))
  WideObj <- LongObj %>%
    arrange(across(all_of(c(SortCols, "SensitivityRule", "MetricOrder")))) %>%
    select(all_of(KeyCols), RuleMetric, Value) %>%
    distinct() %>%
    pivot_wider(names_from = RuleMetric, values_from = Value)
  
  if (length(SortCols) > 0) {
    WideObj <- WideObj %>%
      arrange(across(all_of(SortCols)))
  }
  
  KeepCols <- c(RowCols, intersect(ColumnOrder, names(WideObj)))
  WideObj[, KeepCols, drop = FALSE]
}

BuildVisitOnlyTable <- function(DataObj, RowCols, SortCols, ValueCol) {
  if (nrow(DataObj) == 0) {
    return(data.frame())
  }
  
  VisitValues <- sort(unique(DataObj$Visit))
  LongObj <- DataObj[, c(unique(c(RowCols, SortCols)), "Visit", ValueCol), drop = FALSE]
  names(LongObj)[names(LongObj) == ValueCol] <- "Value"
  ColumnOrder <- paste0("V", VisitValues)
  LongObj$VisitLabel <- factor(paste0("V", LongObj$Visit), levels = ColumnOrder)
  
  KeyCols <- unique(c(RowCols, SortCols))
  WideObj <- LongObj %>%
    arrange(across(all_of(c(SortCols, "Visit")))) %>%
    select(all_of(KeyCols), VisitLabel, Value) %>%
    distinct() %>%
    pivot_wider(names_from = VisitLabel, values_from = Value)
  
  if (length(SortCols) > 0) {
    WideObj <- WideObj %>%
      arrange(across(all_of(SortCols)))
  }
  
  KeepCols <- c(RowCols, intersect(ColumnOrder, names(WideObj)))
  WideObj[, KeepCols, drop = FALSE]
}

BlankRepeatedLabels <- function(DataObj, ColNames) {
  OutputObj <- DataObj
  
  for (ColName in ColNames) {
    if (!(ColName %in% names(OutputObj))) {
      next
    }
    
    ColumnVec <- as.character(OutputObj[[ColName]])
    RepeatIndex <- c(FALSE, ColumnVec[-1] == ColumnVec[-length(ColumnVec)])
    RepeatIndex[is.na(RepeatIndex)] <- FALSE
    ColumnVec[RepeatIndex] <- ""
    OutputObj[[ColName]] <- ColumnVec
  }
  
  OutputObj
}

WriteLatexTable <- function(DataObj, FilePath, CaptionText, LabelText, LeftColCount, Landscape = TRUE, Digits = 3) {
  if (nrow(DataObj) == 0) {
    return(invisible(NULL))
  }
  
  DisplayObj <- DataObj
  
  if ("ScenarioLabel" %in% names(DisplayObj)) {
    DisplayObj <- BlankRepeatedLabels(DisplayObj, c("ScenarioLabel"))
  }
  
  if ("ModelLabel" %in% names(DisplayObj)) {
    DisplayObj <- BlankRepeatedLabels(DisplayObj, c("ModelLabel"))
  }
  
  if ("SupportLabel" %in% names(DisplayObj)) {
    DisplayObj <- BlankRepeatedLabels(DisplayObj, c("SupportLabel"))
  }
  
  if ("TruthLabel" %in% names(DisplayObj)) {
    DisplayObj <- BlankRepeatedLabels(DisplayObj, c("TruthLabel"))
  }
  
  if ("Visit" %in% names(DisplayObj)) {
    DisplayObj$Visit <- as.character(as.integer(DisplayObj$Visit))
  }
  
  if ("Index" %in% names(DisplayObj)) {
    DisplayObj$Index <- as.character(as.integer(DisplayObj$Index))
  }
  
  if (ncol(DisplayObj) > LeftColCount) {
    for (ICol in seq.int(LeftColCount + 1, ncol(DisplayObj))) {
      if (is.numeric(DisplayObj[[ICol]])) {
        DisplayObj[[ICol]] <- FormatFixed(DisplayObj[[ICol]], Digits = Digits)
      }
    }
  }
  
  RightColCount <- max(0L, ncol(DisplayObj) - LeftColCount)
  AlignVec <- c("l", rep("l", LeftColCount), rep("r", RightColCount))
  
  TableObj <- xtable(
    DisplayObj,
    caption = CaptionText,
    label = LabelText,
    align = AlignVec
  )
  
  print(
    TableObj,
    file = FilePath,
    include.rownames = FALSE,
    floating = TRUE,
    floating.environment = if (Landscape) "sidewaystable" else "table",
    table.placement = "htbp",
    booktabs = TRUE,
    sanitize.text.function = identity,
    sanitize.colnames.function = identity,
    sanitize.caption.function = identity,
    comment = FALSE,
    size = "\\scriptsize"
  )
  
  invisible(DisplayObj)
}

LatexDir <- file.path(PooledDir, "LatexTables")
dir.create(LatexDir, recursive = TRUE, showWarnings = FALSE)

Study1AlphaDisplay <- Study1AlphaSummary %>%
  filter(StudyKind == "PrimaryModel") %>%
  PreparePrimaryScenarioDisplay()

Study1AlphaTable <- BuildIndexedMetricTable(
  DataObj = Study1AlphaDisplay,
  RowCols = c("ScenarioLabel"),
  SortCols = c("ScenarioSortOrder"),
  MetricMap = c(TrueValue = "True", MeanBias = "Bias", Coverage95 = "Cov"),
  ParameterStem = "$\\alpha"
)

WriteLatexTable(
  DataObj = Study1AlphaTable,
  FilePath = file.path(LatexDir, "Study1AlphaBiasCoverage.tex"),
  CaptionText = "Simulation Study 1: recovery of $\\alpha_t$ under the mixed boundary model. Entries are mean bias and $95\\%$ credible-interval coverage.",
  LabelText = "tab:sim-study1-alpha-bias-cov",
  LeftColCount = 1
)

Study1DeltaDisplay <- Study1DeltaSummary %>%
  filter(StudyKind == "PrimaryModel") %>%
  PreparePrimaryScenarioDisplay()

Study1DeltaTable <- BuildIndexedMetricTable(
  DataObj = Study1DeltaDisplay,
  RowCols = c("ScenarioLabel"),
  SortCols = c("ScenarioSortOrder"),
  MetricMap = c(TrueValue = "True", MeanBias = "Bias", Coverage95 = "Cov"),
  ParameterStem = "$\\delta"
)

WriteLatexTable(
  DataObj = Study1DeltaTable,
  FilePath = file.path(LatexDir, "Study1DeltaBiasCoverage.tex"),
  CaptionText = "Simulation Study 1: recovery of $\\delta_t$ under the mixed boundary model. Entries are mean bias and $95\\%$ credible-interval coverage.",
  LabelText = "tab:sim-study1-delta-bias-cov",
  LeftColCount = 1
)

Study1BoundaryDisplay <- Study1BoundarySummary %>%
  filter(StudyKind == "PrimaryModel") %>%
  PreparePrimaryScenarioDisplay() %>%
  mutate(
    TreatmentLabel = MakeTreatmentLabel(Treatment),
    TreatmentSortOrder = NormalizeSortOrder(match(TreatmentLabel, c("Ref", "Act")))
  )

Study1LowerBoundaryTable <- BuildVisitMetricTable(
  DataObj = Study1BoundaryDisplay,
  RowCols = c("ScenarioLabel", "TreatmentLabel"),
  SortCols = c("ScenarioSortOrder", "TreatmentSortOrder"),
  MetricMap = c(TrueLowerProb = "True", MeanLowerBias = "Bias", CoverageLower95 = "Cov")
)

WriteLatexTable(
  DataObj = Study1LowerBoundaryTable,
  FilePath = file.path(LatexDir, "Study1LowerBoundaryBiasCoverage.tex"),
  CaptionText = "Simulation Study 1: recovery of lower-bound probabilities under the mixed boundary model. Entries are mean bias and $95\\%$ credible-interval coverage by visit and treatment arm.",
  LabelText = "tab:sim-study1-lower-boundary-bias-cov",
  LeftColCount = 2
)

Study1UpperBoundaryTable <- BuildVisitMetricTable(
  DataObj = Study1BoundaryDisplay,
  RowCols = c("ScenarioLabel", "TreatmentLabel"),
  SortCols = c("ScenarioSortOrder", "TreatmentSortOrder"),
  MetricMap = c(TrueUpperProb = "True", MeanUpperBias = "Bias", CoverageUpper95 = "Cov")
)

WriteLatexTable(
  DataObj = Study1UpperBoundaryTable,
  FilePath = file.path(LatexDir, "Study1UpperBoundaryBiasCoverage.tex"),
  CaptionText = "Simulation Study 1: recovery of upper-bound probabilities under the mixed boundary model. Entries are mean bias and $95\\%$ credible-interval coverage by visit and treatment arm.",
  LabelText = "tab:sim-study1-upper-boundary-bias-cov",
  LeftColCount = 2
)

Study2ObservedDisplay <- Study2ObservedMeanSummary %>%
  filter(StudyKind == "PrimaryModel") %>%
  PreparePrimaryScenarioDisplay() %>%
  mutate(
    ModelLabel = MakeModelLabel(Model),
    ModelSortOrder = NormalizeSortOrder(match(Model, ModelNameOrder)),
    TreatmentLabel = MakeTreatmentLabel(Treatment),
    TreatmentSortOrder = NormalizeSortOrder(match(TreatmentLabel, c("Ref", "Act")))
  )

Study2ObservedTable <- BuildVisitMetricTable(
  DataObj = Study2ObservedDisplay,
  RowCols = c("ScenarioLabel", "ModelLabel", "TreatmentLabel"),
  SortCols = c("ScenarioSortOrder", "ModelSortOrder", "TreatmentSortOrder"),
  MetricMap = c(TrueValue = "True", MeanBias = "Bias", Rmse = "RMSE", Coverage95 = "Cov")
)

WriteLatexTable(
  DataObj = Study2ObservedTable,
  FilePath = file.path(LatexDir, "Study2ObservedMeanBiasRmseCoverage.tex"),
  CaptionText = "Simulation Study 1: observed-scale mean recovery across working models. Entries are mean bias, RMSE, and $95\\%$ credible-interval coverage by visit.",
  LabelText = "tab:sim-study2-observed-mean-bias-rmse-cov",
  LeftColCount = 3
)

Study2ContrastDisplay <- Study2ContrastSummary %>%
  filter(StudyKind == "PrimaryModel") %>%
  PreparePrimaryScenarioDisplay() %>%
  mutate(
    ModelLabel = MakeModelLabel(Model),
    ModelSortOrder = NormalizeSortOrder(match(Model, ModelNameOrder))
  )

Study2ContrastTable <- BuildVisitMetricTable(
  DataObj = Study2ContrastDisplay,
  RowCols = c("ScenarioLabel", "ModelLabel"),
  SortCols = c("ScenarioSortOrder", "ModelSortOrder"),
  MetricMap = c(TrueValue = "True", MeanBias = "Bias", Rmse = "RMSE", Coverage95 = "Cov")
)

WriteLatexTable(
  DataObj = Study2ContrastTable,
  FilePath = file.path(LatexDir, "Study2ContrastBiasRmseCoverage.tex"),
  CaptionText = "Simulation Study 1: treatment-contrast recovery across working models. Entries are mean bias, RMSE, and $95\\%$ credible-interval coverage by visit.",
  LabelText = "tab:sim-study2-contrast-bias-rmse-cov",
  LeftColCount = 2
)

PrimaryMissingnessDisplay <- MissingnessByScenario %>%
  filter(StudyKind == "PrimaryModel") %>%
  PreparePrimaryScenarioDisplay()

PrimaryMissingnessTable <- BuildVisitOnlyTable(
  DataObj = PrimaryMissingnessDisplay,
  RowCols = c("ScenarioLabel"),
  SortCols = c("ScenarioSortOrder"),
  ValueCol = "MeanMissingProportion"
)

WriteLatexTable(
  DataObj = PrimaryMissingnessTable,
  FilePath = file.path(LatexDir, "PrimaryMissingnessByVisit.tex"),
  CaptionText = "Simulation Study 1: mean missing-data proportion by scenario and visit.",
  LabelText = "tab:sim-primary-missingness",
  LeftColCount = 1
)

RbmiMissingnessDisplay <- MissingnessByScenario %>%
  filter(StudyKind == "Rbmi") %>%
  PrepareRbmiScenarioDisplay()

RbmiMissingnessTable <- BuildVisitOnlyTable(
  DataObj = RbmiMissingnessDisplay,
  RowCols = c("SupportLabel", "TruthLabel"),
  SortCols = c("SupportSortOrder", "TruthSortOrder"),
  ValueCol = "MeanMissingProportion"
)

WriteLatexTable(
  DataObj = RbmiMissingnessTable,
  FilePath = file.path(LatexDir, "RbmiMissingnessByVisit.tex"),
  CaptionText = "Simulation Study 2: mean missing-data proportion by support template, truth rule, and visit.",
  LabelText = "tab:sim-rbmi-missingness",
  LeftColCount = 2
)

RbmiFinalDisplay <- RbmiFinalVisitContrastSummary %>%
  filter(StudyKind == "Rbmi") %>%
  PrepareRbmiScenarioDisplay()

RbmiFinalVisitTable <- BuildRuleMetricTable(
  DataObj = RbmiFinalDisplay,
  RowCols = c("SupportLabel", "TruthLabel"),
  SortCols = c("SupportSortOrder", "TruthSortOrder"),
  MetricMap = c(TrueValue = "True", MeanBias = "Bias", Rmse = "RMSE", Coverage95 = "Cov")
)

WriteLatexTable(
  DataObj = RbmiFinalVisitTable,
  FilePath = file.path(LatexDir, "RbmiFinalVisitContrastBiasRmseCoverage.tex"),
  CaptionText = "Simulation Study 2: final-visit treatment-contrast recovery under the RBMI analysis rules. Entries are mean bias, RMSE, and $95\\%$ credible-interval coverage.",
  LabelText = "tab:sim-rbmi-final-visit-bias-rmse-cov",
  LeftColCount = 2
)

RbmiContrastDisplay <- RbmiContrastSummary %>%
  filter(StudyKind == "Rbmi") %>%
  PrepareRbmiScenarioDisplay()

for (SupportValue in SupportLabelOrder) {
  SupportStem <- MakeSupportStem(SupportValue)
  
  SupportContrastTable <- RbmiContrastDisplay %>%
    filter(SupportLabel == SupportValue) %>%
    BuildRuleMetricTable(
      RowCols = c("TruthLabel", "Visit"),
      SortCols = c("TruthSortOrder", "Visit"),
      MetricMap = c(TrueValue = "True", MeanBias = "Bias", Rmse = "RMSE", Coverage95 = "Cov")
    )
  
  WriteLatexTable(
    DataObj = SupportContrastTable,
    FilePath = file.path(LatexDir, paste0("RbmiContrastProfile_", SupportStem, ".tex")),
    CaptionText = paste0(
      "Simulation Study 2: visit-specific treatment-contrast recovery under the RBMI analysis rules for the ",
      tolower(SupportValue),
      " support template. Entries are mean bias, RMSE, and $95\\%$ credible-interval coverage."
    ),
    LabelText = paste0("tab:sim-rbmi-contrast-profile-", tolower(SupportStem)),
    LeftColCount = 2
  )
}

RbmiObservedDisplay <- RbmiObservedMeanSummary %>%
  filter(StudyKind == "Rbmi") %>%
  PrepareRbmiScenarioDisplay() %>%
  mutate(
    TreatmentLabel = MakeTreatmentLabel(Treatment),
    TreatmentSortOrder = NormalizeSortOrder(match(TreatmentLabel, c("Ref", "Act")))
  )

for (SupportValue in SupportLabelOrder) {
  SupportStem <- MakeSupportStem(SupportValue)
  
  for (TreatmentValue in c("Ref", "Act")) {
    TreatmentStem <- MakeTreatmentStem(TreatmentValue)
    
    SupportObservedTable <- RbmiObservedDisplay %>%
      filter(
        SupportLabel == SupportValue,
        TreatmentLabel == TreatmentValue
      ) %>%
      BuildRuleMetricTable(
        RowCols = c("TruthLabel", "Visit"),
        SortCols = c("TruthSortOrder", "Visit"),
        MetricMap = c(TrueValue = "True", MeanBias = "Bias", Rmse = "RMSE", Coverage95 = "Cov")
      )
    
    WriteLatexTable(
      DataObj = SupportObservedTable,
      FilePath = file.path(
        LatexDir,
        paste0("RbmiObservedMean_", SupportStem, "_", TreatmentStem, ".tex")
      ),
      CaptionText = paste0(
        "Simulation Study 2: observed-scale mean recovery for the ",
        ifelse(TreatmentValue == "Ref", "reference", "active"),
        " arm under the RBMI analysis rules for the ",
        tolower(SupportValue),
        " support template. Entries are mean bias, RMSE, and $95\\%$ credible-interval coverage."
      ),
      LabelText = paste0(
        "tab:sim-rbmi-observed-",
        tolower(SupportStem),
        "-",
        tolower(TreatmentStem)
      ),
      LeftColCount = 2
    )
  }
}

LatexFiles <- sort(list.files(LatexDir, pattern = "\\\\.tex$", full.names = TRUE))

cat("\nLaTeX tables written to:\n")
print(basename(LatexFiles))
cat(normalizePath(LatexDir), "\n")