library(HSAUR2)
library(dplyr)
library(cmdstanr)
library(posterior)
library(loo)
library(mvtnorm)
library(xtable)
library(tidyr)
library(ggplot2)
library(bridgesampling)
library(nlme)

set.seed(2026)

if (is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
  stop("CmdStan is not set up. Run set_cmdstan_path() first.")
}

options(cmdstanr_write_stan_file_dir = file.path(tempdir(), "cmdstanr"))
dir.create(getOption("cmdstanr_write_stan_file_dir"), recursive = TRUE, showWarnings = FALSE)

data("BtheB")

DataWide <- BtheB
DataWide$OriginalSubjectId <- seq_len(nrow(DataWide))

VisitVarsModel <- c("bdi.2m", "bdi.3m", "bdi.5m", "bdi.8m")
VisitVarsDescriptive <- c("bdi.pre", "bdi.2m", "bdi.3m", "bdi.5m", "bdi.8m")

VisitInfoModel <- data.frame(
  VisitVar = VisitVarsModel,
  VisitLabel = c("2 months", "3 months", "5 months", "8 months"),
  VisitMonth = c(2, 3, 5, 8)
)

VisitInfoDescriptive <- data.frame(
  VisitVar = VisitVarsDescriptive,
  VisitLabel = c("Baseline", "2 months", "3 months", "5 months", "8 months"),
  VisitMonth = c(0, 2, 3, 5, 8)
)

TVisits <- length(VisitVarsModel)
GroupVar <- "treatment"

YMatAll <- as.matrix(DataWide[, VisitVarsModel])
KeepSubject <- rowSums(!is.na(YMatAll)) > 0L

DroppedSubjects <- DataWide[!KeepSubject, c("OriginalSubjectId", GroupVar, "bdi.pre", VisitVarsModel), drop = FALSE]
print(DroppedSubjects)

DataWide <- DataWide[KeepSubject, , drop = FALSE]
DataWide$SubjectId <- seq_len(nrow(DataWide))

print(names(DataWide))
print(table(DataWide[[GroupVar]], useNA = "ifany"))

GroupLevels <- c("TAU", "BtheB")
ObservedGroups <- sort(unique(as.character(DataWide[[GroupVar]])))

if (!identical(sort(GroupLevels), ObservedGroups)) {
  stop("Unexpected treatment labels in GroupVar.")
}

Treatment <- ifelse(as.character(DataWide[[GroupVar]]) == "BtheB", 1L, 0L)

BaselineBdiRaw <- DataWide[["bdi.pre"]]
BaselineBdi <- as.numeric(scale(BaselineBdiRaw, center = TRUE, scale = FALSE))
YMat <- as.matrix(DataWide[, VisitVarsModel])

NSubjects <- nrow(YMat)
MaxObs <- TVisits

print(data.frame(
  NIncludedSubjects = NSubjects,
  NDroppedNoPostBaseline = nrow(DroppedSubjects)
))

if (nrow(DroppedSubjects) > 0) {
  write.csv(
    DroppedSubjects,
    file = file.path(getwd(), "BtheB_DroppedNoPostBaselineSubjects.csv"),
    row.names = FALSE
  )
}

LowerBound <- 0
UpperBound <- 63
ScoreStep <- 1
ContinuityCorrection <- ScoreStep / 2
ScaleWidth <- UpperBound - LowerBound + ScoreStep

LowerThreshold <- qnorm(ContinuityCorrection / ScaleWidth)
UpperThreshold <- qnorm((ScaleWidth - ContinuityCorrection) / ScaleWidth)

print(data.frame(
  LowerThreshold = LowerThreshold,
  UpperThreshold = UpperThreshold
))

MakeBoundRow <- function(ValueVec, VisitName, GroupName = "All") {
  ObservedValues <- ValueVec[!is.na(ValueVec)]
  NObserved <- length(ObservedValues)
  
  data.frame(
    Visit = VisitName,
    Group = GroupName,
    NObserved = NObserved,
    NMissing = sum(is.na(ValueVec)),
    NAtLower = sum(ObservedValues == LowerBound),
    NAtUpper = sum(ObservedValues == UpperBound),
    PropAtLower = if (NObserved > 0) mean(ObservedValues == LowerBound) else NA_real_,
    PropAtUpper = if (NObserved > 0) mean(ObservedValues == UpperBound) else NA_real_,
    MinObserved = if (NObserved > 0) min(ObservedValues) else NA_real_,
    MaxObserved = if (NObserved > 0) max(ObservedValues) else NA_real_
  )
}

RangeCheck <- data.frame(
  LowerBound = LowerBound,
  UpperBound = UpperBound,
  AnyBelowLower = any(YMat < LowerBound, na.rm = TRUE),
  AnyAboveUpper = any(YMat > UpperBound, na.rm = TRUE),
  OverallMin = min(YMat, na.rm = TRUE),
  OverallMax = max(YMat, na.rm = TRUE)
)

OverallBoundSummary <- MakeBoundRow(
  ValueVec = as.vector(YMat),
  VisitName = "AllPostBaselineVisitsCombined"
)

VisitBoundSummary <- do.call(
  rbind,
  lapply(seq_along(VisitVarsModel), function(IVisit) {
    MakeBoundRow(
      ValueVec = YMat[, IVisit],
      VisitName = VisitVarsModel[IVisit]
    )
  })
)

GroupLevelsObserved <- unique(as.character(DataWide[[GroupVar]]))

VisitBoundSummaryByGroup <- do.call(
  rbind,
  lapply(seq_along(VisitVarsModel), function(IVisit) {
    do.call(
      rbind,
      lapply(GroupLevelsObserved, function(IGroup) {
        GroupMask <- as.character(DataWide[[GroupVar]]) == IGroup
        MakeBoundRow(
          ValueVec = YMat[GroupMask, IVisit],
          VisitName = VisitVarsModel[IVisit],
          GroupName = IGroup
        )
      })
    )
  })
)

print(RangeCheck)
print(OverallBoundSummary)
print(VisitBoundSummary)
print(VisitBoundSummaryByGroup)

SubjectZeroSummary <- data.frame(
  NSubjectsWithAnyZero = sum(apply(YMat == LowerBound, 1, function(X) any(X, na.rm = TRUE))),
  PropSubjectsWithAnyZero = mean(apply(YMat == LowerBound, 1, function(X) any(X, na.rm = TRUE)))
)

print(SubjectZeroSummary)

SubjectZeroByGroup <- DataWide %>%
  mutate(AnyZero = apply(YMat == LowerBound, 1, function(X) any(X, na.rm = TRUE))) %>%
  group_by(.data[[GroupVar]]) %>%
  summarise(
    NSubjects = n(),
    NSubjectsWithAnyZero = sum(AnyZero),
    PropSubjectsWithAnyZero = mean(AnyZero),
    .groups = "drop"
  )

print(SubjectZeroByGroup)

MakeInteriorH <- function(YValue, LowerBound, UpperBound, LowerThreshold, UpperThreshold) {
  LowerProb <- pnorm(LowerThreshold)
  UpperProb <- pnorm(UpperThreshold)
  DeltaProb <- UpperProb - LowerProb
  UValue <- LowerProb + DeltaProb * ((YValue - LowerBound) / (UpperBound - LowerBound))
  qnorm(UValue)
}

ComputeInteriorLogJacobian <- function(HVec, LowerBound, UpperBound, LowerThreshold, UpperThreshold) {
  DeltaProb <- pnorm(UpperThreshold) - pnorm(LowerThreshold)
  sum(log(DeltaProb) - log(UpperBound - LowerBound) - dnorm(HVec, log = TRUE))
}

StabilizeCovariance <- function(SigmaMat, Epsilon = 1e-10) {
  SigmaMat <- (SigmaMat + t(SigmaMat)) / 2
  EigenValues <- eigen(SigmaMat, symmetric = TRUE, only.values = TRUE)$values
  
  if (min(EigenValues) < Epsilon) {
    SigmaMat <- SigmaMat + diag(Epsilon - min(EigenValues) + 1e-12, nrow(SigmaMat))
  }
  
  SigmaMat
}

NObs <- integer(NSubjects)
ObsIndex <- matrix(1L, nrow = NSubjects, ncol = MaxObs)
YObsPad <- matrix(0, nrow = NSubjects, ncol = MaxObs)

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
    YObsPad[ISubj, seq_len(NObs[ISubj])] <- YMat[ISubj, ObsPos]
    
    for (J in seq_len(NObs[ISubj])) {
      YValue <- YMat[ISubj, ObsPos[J]]
      
      if (YValue == LowerBound) {
        TotalLowerObserved <- TotalLowerObserved + 1L
        ObsTypePad[ISubj, J] <- 1L
        LowerIndexPad[ISubj, J] <- TotalLowerObserved
      } else if (YValue == UpperBound) {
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

TotalLowerObservedStan <- max(1L, TotalLowerObserved)
TotalUpperObservedStan <- max(1L, TotalUpperObserved)

print(data.frame(
  TotalLowerObserved = TotalLowerObserved,
  TotalUpperObserved = TotalUpperObserved
))

GaussianStanData <- list(
  NSubjects = NSubjects,
  TVisits = TVisits,
  MaxObs = MaxObs,
  Treatment = as.integer(Treatment),
  BaselineBdi = as.vector(BaselineBdi),
  NObs = as.integer(NObs),
  ObsIndex = ObsIndex,
  YObsPad = YObsPad
)

MixedSubjectLogJacobian <- numeric(NSubjects)

for (ISubj in seq_len(NSubjects)) {
  NThis <- NObs[ISubj]
  
  if (NThis > 0) {
    InteriorMaskThis <- ObsTypePad[ISubj, seq_len(NThis)] == 2L
    
    if (any(InteriorMaskThis)) {
      HInteriorThis <- HInteriorPad[ISubj, seq_len(NThis)][InteriorMaskThis]
      
      MixedSubjectLogJacobian[ISubj] <- ComputeInteriorLogJacobian(
        HVec = HInteriorThis,
        LowerBound = LowerBound,
        UpperBound = UpperBound,
        LowerThreshold = LowerThreshold,
        UpperThreshold = UpperThreshold
      )
    }
  }
}

MixedStanData <- list(
  NSubjects = NSubjects,
  TVisits = TVisits,
  MaxObs = MaxObs,
  Treatment = as.integer(Treatment),
  BaselineBdi = as.vector(BaselineBdi),
  NObs = as.integer(NObs),
  ObsIndex = ObsIndex,
  ObsTypePad = ObsTypePad,
  HInteriorPad = HInteriorPad,
  LowerIndexPad = LowerIndexPad,
  UpperIndexPad = UpperIndexPad,
  TotalLowerObserved = as.integer(TotalLowerObserved),
  TotalUpperObserved = as.integer(TotalUpperObserved),
  TotalLowerObservedStan = as.integer(TotalLowerObservedStan),
  TotalUpperObservedStan = as.integer(TotalUpperObservedStan),
  LowerThreshold = LowerThreshold,
  UpperThreshold = UpperThreshold,
  SubjectLogJacobian = as.vector(MixedSubjectLogJacobian)
)

ContinuousBoundedHObsPad <- matrix(0, nrow = NSubjects, ncol = MaxObs)
ContinuousBoundedSubjectLogJacobian <- numeric(NSubjects)

for (ISubj in seq_len(NSubjects)) {
  NThis <- NObs[ISubj]
  
  if (NThis > 0) {
    HObserved <- vapply(
      YObsPad[ISubj, seq_len(NThis)],
      FUN = MakeInteriorH,
      FUN.VALUE = numeric(1),
      LowerBound = LowerBound,
      UpperBound = UpperBound,
      LowerThreshold = LowerThreshold,
      UpperThreshold = UpperThreshold
    )
    
    ContinuousBoundedHObsPad[ISubj, seq_len(NThis)] <- HObserved
    
    ContinuousBoundedSubjectLogJacobian[ISubj] <- ComputeInteriorLogJacobian(
      HVec = HObserved,
      LowerBound = LowerBound,
      UpperBound = UpperBound,
      LowerThreshold = LowerThreshold,
      UpperThreshold = UpperThreshold
    )
  }
}

ContinuousBoundedStanData <- list(
  NSubjects = NSubjects,
  TVisits = TVisits,
  MaxObs = MaxObs,
  Treatment = as.integer(Treatment),
  BaselineBdi = as.vector(BaselineBdi),
  NObs = as.integer(NObs),
  ObsIndex = ObsIndex,
  HObsPad = ContinuousBoundedHObsPad,
  SubjectLogJacobian = as.vector(ContinuousBoundedSubjectLogJacobian)
)

MotivationDir <- file.path(getwd(), "BtheB_Motivation")
dir.create(MotivationDir, recursive = TRUE, showWarnings = FALSE)

SourceNote <- c(
  "BtheB data source note",
  "The BtheB data in HSAUR2 come from a randomized clinical trial of the computerized cognitive-behavioural therapy program Beating the Blues versus Treatment as Usual in primary care.",
  "HSAUR2 cites: Proudfoot, J., Goldberg, D., Mann, A., Everitt, B. S., Marks, I., and Gray, J. A. (2003). Computerized, interactive, multimedia cognitive-behavioural program for anxiety and depression in general practice. Psychological Medicine, 33(2), 217-227."
)

writeLines(SourceNote, con = file.path(MotivationDir, "DatasetSource.txt"))

DataLong <- DataWide %>%
  select(SubjectId, all_of(GroupVar), drug, length, all_of(VisitVarsDescriptive)) %>%
  pivot_longer(
    cols = all_of(VisitVarsDescriptive),
    names_to = "VisitVar",
    values_to = "Bdi"
  ) %>%
  left_join(VisitInfoDescriptive, by = "VisitVar") %>%
  mutate(
    VisitLabel = factor(VisitLabel, levels = VisitInfoDescriptive$VisitLabel),
    VisitMonth = VisitMonth,
    AtLower = !is.na(Bdi) & Bdi == LowerBound,
    AtUpper = !is.na(Bdi) & Bdi == UpperBound,
    Missing = is.na(Bdi)
  )

DataLongPost <- DataLong %>%
  filter(VisitVar %in% VisitVarsModel) %>%
  mutate(
    VisitLabel = factor(VisitLabel, levels = VisitInfoModel$VisitLabel)
  )

write.csv(DataLong, file = file.path(MotivationDir, "BtheB_BtheBLong.csv"), row.names = FALSE)

DataSnapshot <- DataLong %>%
  select(SubjectId, all_of(GroupVar), drug, length, VisitLabel, VisitMonth, Bdi, AtLower, AtUpper, Missing) %>%
  head(20)

write.csv(DataSnapshot, file = file.path(MotivationDir, "BtheB_DataSnapshot.csv"), row.names = FALSE)

BaselineSummary <- DataWide %>%
  group_by(.data[[GroupVar]]) %>%
  summarise(
    NSubjects = n(),
    MeanBaselineBdi = mean(`bdi.pre`, na.rm = TRUE),
    SdBaselineBdi = sd(`bdi.pre`, na.rm = TRUE),
    MedianBaselineBdi = median(`bdi.pre`, na.rm = TRUE),
    Q1BaselineBdi = quantile(`bdi.pre`, probs = 0.25, na.rm = TRUE),
    Q3BaselineBdi = quantile(`bdi.pre`, probs = 0.75, na.rm = TRUE),
    .groups = "drop"
  )

BaselineDrugSummary <- DataWide %>%
  count(.data[[GroupVar]], drug) %>%
  group_by(.data[[GroupVar]]) %>%
  mutate(Prop = n / sum(n)) %>%
  ungroup()

BaselineLengthSummary <- DataWide %>%
  count(.data[[GroupVar]], length) %>%
  group_by(.data[[GroupVar]]) %>%
  mutate(Prop = n / sum(n)) %>%
  ungroup()

LongitudinalSummary <- DataLong %>%
  group_by(.data[[GroupVar]], VisitLabel, VisitMonth) %>%
  summarise(
    NObserved = sum(!is.na(Bdi)),
    NMissing = sum(is.na(Bdi)),
    MeanBdi = mean(Bdi, na.rm = TRUE),
    SdBdi = sd(Bdi, na.rm = TRUE),
    MedianBdi = median(Bdi, na.rm = TRUE),
    Q1Bdi = quantile(Bdi, probs = 0.25, na.rm = TRUE),
    Q3Bdi = quantile(Bdi, probs = 0.75, na.rm = TRUE),
    NAtLower = sum(AtLower, na.rm = TRUE),
    NAtUpper = sum(AtUpper, na.rm = TRUE),
    PropAtLower = mean(AtLower, na.rm = TRUE),
    PropAtUpper = mean(AtUpper, na.rm = TRUE),
    .groups = "drop"
  )

LongitudinalSummaryPost <- DataLongPost %>%
  group_by(.data[[GroupVar]], VisitLabel, VisitMonth) %>%
  summarise(
    NObserved = sum(!is.na(Bdi)),
    NMissing = sum(is.na(Bdi)),
    MeanBdi = mean(Bdi, na.rm = TRUE),
    SdBdi = sd(Bdi, na.rm = TRUE),
    MedianBdi = median(Bdi, na.rm = TRUE),
    Q1Bdi = quantile(Bdi, probs = 0.25, na.rm = TRUE),
    Q3Bdi = quantile(Bdi, probs = 0.75, na.rm = TRUE),
    NAtLower = sum(AtLower, na.rm = TRUE),
    NAtUpper = sum(AtUpper, na.rm = TRUE),
    PropAtLower = mean(AtLower, na.rm = TRUE),
    PropAtUpper = mean(AtUpper, na.rm = TRUE),
    .groups = "drop"
  )

MissingnessSummaryByVisit <- DataLong %>%
  group_by(.data[[GroupVar]], VisitLabel, VisitMonth) %>%
  summarise(
    NSubjects = n(),
    NMissing = sum(Missing),
    PropMissing = mean(Missing),
    .groups = "drop"
  )

MissingnessSummaryByVisitPost <- DataLongPost %>%
  group_by(.data[[GroupVar]], VisitLabel, VisitMonth) %>%
  summarise(
    NSubjects = n(),
    NMissing = sum(Missing),
    PropMissing = mean(Missing),
    .groups = "drop"
  )

GetMonotoneFlag <- function(ValueVec) {
  MissingVec <- is.na(ValueVec)
  FirstMissing <- match(TRUE, MissingVec, nomatch = 0)
  
  if (FirstMissing == 0) {
    return(TRUE)
  }
  
  all(MissingVec[FirstMissing:length(MissingVec)])
}

MissingPatternSummary <- DataWide %>%
  mutate(
    MissingPattern = apply(
      is.na(select(., all_of(VisitVarsDescriptive))),
      1,
      function(X) paste(ifelse(X, "M", "O"), collapse = "")
    ),
    MonotonePattern = apply(
      select(., all_of(VisitVarsDescriptive)),
      1,
      GetMonotoneFlag
    )
  ) %>%
  count(.data[[GroupVar]], MissingPattern, MonotonePattern, name = "Count") %>%
  group_by(.data[[GroupVar]]) %>%
  mutate(Prop = Count / sum(Count)) %>%
  ungroup() %>%
  arrange(.data[[GroupVar]], desc(Count))

OverallObservedSummary <- DataLong %>%
  summarise(
    NTotal = n(),
    NObserved = sum(!is.na(Bdi)),
    NMissing = sum(is.na(Bdi)),
    OverallMin = min(Bdi, na.rm = TRUE),
    OverallMax = max(Bdi, na.rm = TRUE),
    NAtLower = sum(AtLower, na.rm = TRUE),
    NAtUpper = sum(AtUpper, na.rm = TRUE),
    PropAtLower = mean(AtLower, na.rm = TRUE),
    PropAtUpper = mean(AtUpper, na.rm = TRUE)
  )

OverallObservedSummaryPost <- DataLongPost %>%
  summarise(
    NTotal = n(),
    NObserved = sum(!is.na(Bdi)),
    NMissing = sum(is.na(Bdi)),
    OverallMin = min(Bdi, na.rm = TRUE),
    OverallMax = max(Bdi, na.rm = TRUE),
    NAtLower = sum(AtLower, na.rm = TRUE),
    NAtUpper = sum(AtUpper, na.rm = TRUE),
    PropAtLower = mean(AtLower, na.rm = TRUE),
    PropAtUpper = mean(AtUpper, na.rm = TRUE)
  )

write.csv(BaselineSummary, file = file.path(MotivationDir, "BtheB_BaselineSummary.csv"), row.names = FALSE)
write.csv(BaselineDrugSummary, file = file.path(MotivationDir, "BtheB_BaselineDrugSummary.csv"), row.names = FALSE)
write.csv(BaselineLengthSummary, file = file.path(MotivationDir, "BtheB_BaselineLengthSummary.csv"), row.names = FALSE)
write.csv(LongitudinalSummary, file = file.path(MotivationDir, "BtheB_LongitudinalSummary.csv"), row.names = FALSE)
write.csv(LongitudinalSummaryPost, file = file.path(MotivationDir, "BtheB_LongitudinalSummaryPost.csv"), row.names = FALSE)
write.csv(MissingnessSummaryByVisit, file = file.path(MotivationDir, "BtheB_MissingnessSummaryByVisit.csv"), row.names = FALSE)
write.csv(MissingnessSummaryByVisitPost, file = file.path(MotivationDir, "BtheB_MissingnessSummaryByVisitPost.csv"), row.names = FALSE)
write.csv(MissingPatternSummary, file = file.path(MotivationDir, "BtheB_MissingPatternSummary.csv"), row.names = FALSE)
write.csv(OverallObservedSummary, file = file.path(MotivationDir, "BtheB_OverallObservedSummary.csv"), row.names = FALSE)
write.csv(OverallObservedSummaryPost, file = file.path(MotivationDir, "BtheB_OverallObservedSummaryPost.csv"), row.names = FALSE)

MonthBreaks <- VisitInfoDescriptive$VisitMonth
MonthLabels <- as.character(VisitInfoDescriptive$VisitMonth)

DistributionPlotData <- DataLong %>%
  filter(!is.na(Bdi)) %>%
  mutate(
    MonthFactor = factor(
      VisitMonth,
      levels = MonthBreaks,
      labels = MonthLabels
    )
  )

MeanProfileSummary <- DataLong %>%
  group_by(.data[[GroupVar]], VisitLabel, VisitMonth) %>%
  summarise(
    NObserved = sum(!is.na(Bdi)),
    MeanBdi = mean(Bdi, na.rm = TRUE),
    SdBdi = sd(Bdi, na.rm = TRUE),
    SebBdi = SdBdi / sqrt(NObserved),
    LowerCi = MeanBdi - qnorm(0.975) * SebBdi,
    UpperCi = MeanBdi + qnorm(0.975) * SebBdi,
    .groups = "drop"
  )

DistributionPlot <- ggplot(
  DistributionPlotData,
  aes(x = MonthFactor, y = Bdi, fill = .data[[GroupVar]])
) +
  geom_hline(
    yintercept = c(0, 63),
    linetype = "dashed",
    linewidth = 0.5,
    color = "grey45"
  ) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.55,
    width = 0.72,
    position = position_dodge(width = 0.75),
    color = "black",
    linewidth = 0.55,
    show.legend = TRUE
  ) +
  geom_point(
    aes(shape = .data[[GroupVar]], fill = .data[[GroupVar]]),
    position = position_jitterdodge(
      jitter.width = 0.12,
      dodge.width = 0.75
    ),
    color = "black",
    alpha = 0.9,
    size = 2.3,
    stroke = 0.5,
    show.legend = TRUE
  ) +
  scale_shape_manual(values = c(21, 24)) +
  coord_cartesian(ylim = c(-2, 63)) +
  scale_y_continuous(
    limits = c(-2, 63),
    breaks = c(seq(0, 60, by = 10), 63),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(
    title = NULL,
    x = "Month",
    y = "BDI-II",
    fill = "Treatment",
    shape = "Treatment"
  ) +
  scale_fill_manual(
    values = c("TAU" = "#E8897D", "BtheB" = "#3C8DC5")
  ) +
  guides(
    fill = guide_legend(
      nrow = 1,
      override.aes = list(
        shape = c(21, 24),
        color = "black",
        alpha = 0.55,
        size = 4.5,
        stroke = 0.5
      )
    ),
    shape = "none"
  ) +
  theme_classic(base_size = 18) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.55, color = "black"),
    axis.title = element_text(size = 21),
    axis.text = element_text(size = 18),
    legend.title = element_text(size = 19),
    legend.text = element_text(size = 17),
    legend.position = "bottom",
    legend.key.height = grid::unit(2.8, "lines"),
    legend.key.width = grid::unit(2.0, "lines"),
    legend.spacing.x = grid::unit(0.9, "lines"),
    plot.title = element_blank()
  )

MeanProfilePlotData <- MeanProfileSummary %>%
  mutate(
    VisitMonthPlot = VisitMonth + ifelse(.data[[GroupVar]] == "TAU", -0.10, 0.10)
  )

DrawKeyCiLinePoint <- function(Data, Params, Size) {
  DataLine <- Data
  DataPoint <- Data
  DataPoint$colour <- "black"
  
  grid::grobTree(
    ggplot2::draw_key_vpath(Data, Params, Size),
    ggplot2::draw_key_path(DataLine, Params, Size),
    ggplot2::draw_key_point(DataPoint, Params, Size)
  )
}

MeanProfilePlot <- ggplot(
  MeanProfilePlotData,
  aes(
    x = VisitMonthPlot,
    y = MeanBdi,
    group = .data[[GroupVar]],
    color = .data[[GroupVar]]
  )
) +
  geom_errorbar(
    aes(ymin = LowerCi, ymax = UpperCi),
    width = 0.12,
    linewidth = 0.75,
    show.legend = FALSE
  ) +
  geom_line(
    linewidth = 1.0,
    key_glyph = DrawKeyCiLinePoint
  ) +
  geom_point(
    aes(
      shape = .data[[GroupVar]],
      fill = .data[[GroupVar]]
    ),
    color = "black",
    size = 3.2,
    stroke = 0.55,
    show.legend = FALSE
  ) +
  scale_x_continuous(
    breaks = MonthBreaks,
    labels = MonthLabels
  ) +
  scale_y_continuous(
    breaks = seq(0, 30, by = 5),
    limits = c(0, 30),
    expand = expansion(mult = c(0, 0.03))
  ) +
  scale_shape_manual(
    values = c("TAU" = 21, "BtheB" = 24)
  ) +
  scale_fill_manual(
    values = c("TAU" = "#E8897D", "BtheB" = "#3C8DC5")
  ) +
  scale_color_manual(
    values = c("TAU" = "#E8897D", "BtheB" = "#3C8DC5"),
    name = "Treatment"
  ) +
  labs(
    title = NULL,
    x = "Month",
    y = "Mean BDI-II"
  ) +
  guides(
    color = guide_legend(
      nrow = 1,
      override.aes = list(
        shape = c(21, 24),
        fill = c("#E8897D", "#3C8DC5"),
        linewidth = 1.0,
        size = 4.5,
        stroke = 0.55,
        alpha = 1
      )
    )
  ) +
  theme_classic(base_size = 18) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.55, color = "black"),
    axis.title = element_text(size = 21),
    axis.text = element_text(size = 18),
    legend.title = element_text(size = 19),
    legend.text = element_text(size = 17),
    legend.position = "bottom",
    legend.key.height = grid::unit(3.0, "lines"),
    legend.key.width = grid::unit(2.1, "lines"),
    legend.spacing.x = grid::unit(0.9, "lines"),
    plot.title = element_blank()
  )

LowerBoundPlot <- ggplot(
  LongitudinalSummary,
  aes(
    x = VisitMonth,
    y = PropAtLower,
    group = .data[[GroupVar]],
    color = .data[[GroupVar]]
  )
) +
  geom_line(linewidth = 1.0) +
  geom_point(
    aes(
      shape = .data[[GroupVar]],
      fill = .data[[GroupVar]],
      color = .data[[GroupVar]]
    ),
    size = 3.2,
    stroke = 0.55
  ) +
  geom_point(
    aes(shape = .data[[GroupVar]]),
    color = "black",
    fill = NA,
    size = 3.2,
    stroke = 0.55,
    show.legend = FALSE
  ) +
  scale_x_continuous(
    breaks = MonthBreaks,
    labels = MonthLabels
  ) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    breaks = seq(0, 0.10, by = 0.02),
    limits = c(-0.005, 0.10),
    expand = expansion(mult = c(0, 0.03))
  ) +
  scale_shape_manual(
    name = "Treatment",
    values = c("TAU" = 21, "BtheB" = 24)
  ) +
  scale_fill_manual(
    name = "Treatment",
    values = c("TAU" = "#E8897D", "BtheB" = "#3C8DC5")
  ) +
  scale_color_manual(
    name = "Treatment",
    values = c("TAU" = "#E8897D", "BtheB" = "#3C8DC5")
  ) +
  labs(
    title = NULL,
    x = "Month",
    y = "Proportion at lower bound"
  ) +
  guides(
    color = guide_legend(
      nrow = 1,
      override.aes = list(
        shape = c(21, 24),
        fill = c("#E8897D", "#3C8DC5"),
        linewidth = 1.0,
        size = 4.5,
        stroke = 0.55
      )
    ),
    fill = "none",
    shape = "none"
  ) +
  theme_classic(base_size = 18) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.55, color = "black"),
    axis.title = element_text(size = 21),
    axis.text = element_text(size = 18),
    legend.title = element_text(size = 19),
    legend.text = element_text(size = 17),
    legend.position = "bottom",
    legend.key.height = grid::unit(2.8, "lines"),
    legend.key.width = grid::unit(2.0, "lines"),
    legend.spacing.x = grid::unit(0.9, "lines"),
    plot.title = element_blank()
  )

MissingnessPlot <- ggplot(
  MissingnessSummaryByVisit,
  aes(
    x = VisitMonth,
    y = PropMissing,
    group = .data[[GroupVar]],
    color = .data[[GroupVar]]
  )
) +
  geom_line(linewidth = 1.0) +
  geom_point(
    aes(
      shape = .data[[GroupVar]],
      fill = .data[[GroupVar]],
      color = .data[[GroupVar]]
    ),
    size = 3.2,
    stroke = 0.55
  ) +
  geom_point(
    aes(shape = .data[[GroupVar]]),
    color = "black",
    fill = NA,
    size = 3.2,
    stroke = 0.55,
    show.legend = FALSE
  ) +
  scale_x_continuous(
    breaks = MonthBreaks,
    labels = MonthLabels
  ) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    breaks = seq(0, 0.5, by = 0.1),
    limits = c(-0.02, 0.5),
    expand = expansion(mult = c(0, 0.03))
  ) +
  scale_shape_manual(
    name = "Treatment",
    values = c("TAU" = 21, "BtheB" = 24)
  ) +
  scale_fill_manual(
    name = "Treatment",
    values = c("TAU" = "#E8897D", "BtheB" = "#3C8DC5")
  ) +
  scale_color_manual(
    name = "Treatment",
    values = c("TAU" = "#E8897D", "BtheB" = "#3C8DC5")
  ) +
  labs(
    title = NULL,
    x = "Month",
    y = "Proportion missing"
  ) +
  guides(
    color = guide_legend(
      nrow = 1,
      override.aes = list(
        shape = c(21, 24),
        fill = c("#E8897D", "#3C8DC5"),
        linewidth = 1.0,
        size = 4.5,
        stroke = 0.55
      )
    ),
    fill = "none",
    shape = "none"
  ) +
  theme_classic(base_size = 18) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.55, color = "black"),
    axis.title = element_text(size = 21),
    axis.text = element_text(size = 18),
    legend.title = element_text(size = 19),
    legend.text = element_text(size = 17),
    legend.position = "bottom",
    legend.key.height = grid::unit(2.8, "lines"),
    legend.key.width = grid::unit(2.0, "lines"),
    legend.spacing.x = grid::unit(0.9, "lines"),
    plot.title = element_blank()
  )

SpaghettiPlotData <- DataLong %>%
  filter(!is.na(Bdi))

LastObservedEarly <- DataLongPost %>%
  filter(!is.na(Bdi)) %>%
  group_by(SubjectId) %>%
  slice_max(order_by = VisitMonth, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  filter(VisitMonth < max(VisitInfoModel$VisitMonth))

SpaghettiPlot <- ggplot(
  SpaghettiPlotData,
  aes(
    x = VisitMonth,
    y = Bdi,
    group = SubjectId,
    color = .data[[GroupVar]]
  )
) +
  geom_line(
    linewidth = 0.75,
    alpha = 0.35
  ) +
  geom_point(
    aes(shape = .data[[GroupVar]]),
    size = 1.8,
    alpha = 0.55
  ) +
  geom_point(
    data = LastObservedEarly,
    aes(x = VisitMonth, y = Bdi),
    inherit.aes = FALSE,
    shape = 1,
    size = 4.0,
    stroke = 1.0,
    color = "black"
  ) +
  facet_wrap(as.formula(paste("~", GroupVar)), ncol = 2) +
  scale_x_continuous(
    breaks = MonthBreaks,
    labels = MonthLabels
  ) +
  scale_y_continuous(
    breaks = c(seq(0, 60, by = 10), 63),
    limits = c(-2, 63),
    expand = expansion(mult = c(0, 0.03))
  ) +
  scale_color_manual(
    values = c("TAU" = "#E8897D", "BtheB" = "#3C8DC5")
  ) +
  scale_shape_manual(values = c("TAU" = 16, "BtheB" = 17)) +
  labs(
    title = NULL,
    x = "Month",
    y = "BDI-II"
  ) +
  theme_classic(base_size = 18) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.55, color = "black"),
    axis.title = element_text(size = 21),
    axis.text = element_text(size = 18),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.55),
    strip.text = element_text(size = 18),
    legend.position = "none",
    plot.title = element_blank()
  )

ggsave(
  filename = file.path(MotivationDir, "BtheB_DistributionPlot.pdf"),
  plot = DistributionPlot,
  width = 10,
  height = 7.5,
  device = cairo_pdf
)

ggsave(
  filename = file.path(MotivationDir, "BtheB_MeanProfilePlot.pdf"),
  plot = MeanProfilePlot,
  width = 10,
  height = 7.5,
  device = cairo_pdf
)

ggsave(
  filename = file.path(MotivationDir, "BtheB_LowerBoundPlot.pdf"),
  plot = LowerBoundPlot,
  width = 10,
  height = 7.5,
  device = cairo_pdf
)

ggsave(
  filename = file.path(MotivationDir, "BtheB_MissingnessPlot.pdf"),
  plot = MissingnessPlot,
  width = 10,
  height = 7.5,
  device = cairo_pdf
)

ggsave(
  filename = file.path(MotivationDir, "BtheB_SpaghettiPlot.pdf"),
  plot = SpaghettiPlot,
  width = 13.5,
  height = 7.5,
  device = cairo_pdf
)

print(BaselineSummary)
print(LongitudinalSummary)
print(LongitudinalSummaryPost)
print(MissingPatternSummary)
print(OverallObservedSummary)
print(OverallObservedSummaryPost)

LastAvailableZeroSummary <- DataWide %>%
  select(SubjectId, all_of(GroupVar), all_of(VisitVarsDescriptive)) %>%
  tidyr::pivot_longer(
    cols = all_of(VisitVarsDescriptive),
    names_to = "VisitVar",
    values_to = "Bdi"
  ) %>%
  left_join(VisitInfoDescriptive, by = "VisitVar") %>%
  filter(!is.na(Bdi)) %>%
  group_by(SubjectId) %>%
  slice_max(order_by = VisitMonth, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  filter(VisitMonth < max(VisitInfoDescriptive$VisitMonth))

NLastAvailableZero <- LastAvailableZeroSummary %>%
  summarise(
    NSubjectsEarlyDiscontinued = n(),
    NZeroAtLastAvailableVisit = sum(Bdi == 0),
    PropZeroAtLastAvailableVisit = mean(Bdi == 0)
  )

NLastAvailableZeroByGroup <- LastAvailableZeroSummary %>%
  group_by(.data[[GroupVar]]) %>%
  summarise(
    NSubjectsEarlyDiscontinued = n(),
    NZeroAtLastAvailableVisit = sum(Bdi == 0),
    PropZeroAtLastAvailableVisit = mean(Bdi == 0),
    .groups = "drop"
  )

LastAvailableZeroSubjects <- LastAvailableZeroSummary %>%
  filter(Bdi == 0) %>%
  select(SubjectId, all_of(GroupVar), VisitVar, VisitLabel, VisitMonth, Bdi)

print(NLastAvailableZero)
print(NLastAvailableZeroByGroup)
print(LastAvailableZeroSubjects)

GaussianLongitudinal <- "
data {
    int<lower=1> NSubjects;
    int<lower=1> TVisits;
    int<lower=1> MaxObs;
    array[NSubjects] int<lower=0, upper=1> Treatment;
    array[NSubjects] int<lower=0, upper=MaxObs> NObs;
    array[NSubjects, MaxObs] int<lower=1, upper=TVisits> ObsIndex;
    matrix[NSubjects, MaxObs] YObsPad;
    vector[NSubjects] BaselineBdi;
}
parameters {
    vector[TVisits] Alpha;
    vector[TVisits] Delta;
    vector<lower=0>[TVisits] SigmaScale;
    cholesky_factor_corr[TVisits] LCorr;
    vector[TVisits] BetaBaseline;
}
transformed parameters {
    matrix[TVisits, TVisits] LSigma;
    matrix[TVisits, TVisits] Sigma;

    LSigma = diag_pre_multiply(SigmaScale, LCorr);
    Sigma = multiply_lower_tri_self_transpose(LSigma);
}
model {
    target += normal_lpdf(Alpha | 0, 100);
    target += normal_lpdf(Delta | 0, 100);
    target += normal_lpdf(BetaBaseline | 0, 100);
    target += student_t_lpdf(SigmaScale | 3, 0, 10)
              - num_elements(SigmaScale) * student_t_lccdf(0 | 3, 0, 10);
    target += lkj_corr_cholesky_lpdf(LCorr | 1);

    for (ISubj in 1:NSubjects) {
        int NThis;
        vector[TVisits] MuFull;
        vector[MaxObs] YThisPad;
        vector[MaxObs] MuObsPad;
        matrix[MaxObs, MaxObs] SigmaObsPad;

        NThis = NObs[ISubj];
        MuFull = Alpha + BetaBaseline * BaselineBdi[ISubj] + Treatment[ISubj] * Delta;

        for (J in 1:MaxObs) {
            YThisPad[J] = 0;
            MuObsPad[J] = 0;
            for (K in 1:MaxObs) {
                SigmaObsPad[J, K] = 0;
            }
        }

        if (NThis > 0) {
            for (J in 1:NThis) {
                YThisPad[J] = YObsPad[ISubj, J];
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
generated quantities {
    vector[NSubjects] LogLik;

    for (ISubj in 1:NSubjects) {
        int NThis;
        vector[TVisits] MuFull;
        vector[MaxObs] YThisPad;
        vector[MaxObs] MuObsPad;
        matrix[MaxObs, MaxObs] SigmaObsPad;

        NThis = NObs[ISubj];
        MuFull = Alpha + BetaBaseline * BaselineBdi[ISubj] + Treatment[ISubj] * Delta;

        for (J in 1:MaxObs) {
            YThisPad[J] = 0;
            MuObsPad[J] = 0;
            for (K in 1:MaxObs) {
                SigmaObsPad[J, K] = 0;
            }
        }

        if (NThis > 0) {
            for (J in 1:NThis) {
                YThisPad[J] = YObsPad[ISubj, J];
                MuObsPad[J] = MuFull[ObsIndex[ISubj, J]];
            }

            for (J in 1:NThis) {
                for (K in 1:NThis) {
                    SigmaObsPad[J, K] = Sigma[ObsIndex[ISubj, J], ObsIndex[ISubj, K]];
                }
            }

            LogLik[ISubj] = multi_normal_lpdf(
                segment(YThisPad, 1, NThis) |
                segment(MuObsPad, 1, NThis),
                block(SigmaObsPad, 1, 1, NThis, NThis)
            );
        } else {
            LogLik[ISubj] = 0;
        }
    }
}
"

ContinuousBoundedLongitudinal <- "
data {
    int<lower=1> NSubjects;
    int<lower=1> TVisits;
    int<lower=1> MaxObs;
    array[NSubjects] int<lower=0, upper=1> Treatment;
    array[NSubjects] int<lower=0, upper=MaxObs> NObs;
    array[NSubjects, MaxObs] int<lower=1, upper=TVisits> ObsIndex;
    matrix[NSubjects, MaxObs] HObsPad;
    vector[NSubjects] SubjectLogJacobian;
    vector[NSubjects] BaselineBdi;
}
parameters {
    vector[TVisits] Alpha;
    vector[TVisits] Delta;
    vector<lower=0>[TVisits] SigmaScale;
    cholesky_factor_corr[TVisits] LCorr;
    vector[TVisits] BetaBaseline;
}
transformed parameters {
    matrix[TVisits, TVisits] LSigma;
    matrix[TVisits, TVisits] Sigma;

    LSigma = diag_pre_multiply(SigmaScale, LCorr);
    Sigma = multiply_lower_tri_self_transpose(LSigma);
}
model {
    target += normal_lpdf(Alpha | 0, 100);
    target += normal_lpdf(Delta | 0, 100);
    target += normal_lpdf(BetaBaseline | 0, 100);
    target += student_t_lpdf(SigmaScale | 3, 0, 10)
              - num_elements(SigmaScale) * student_t_lccdf(0 | 3, 0, 10);
    target += lkj_corr_cholesky_lpdf(LCorr | 1);

    for (ISubj in 1:NSubjects) {
        int NThis;
        vector[TVisits] MuFull;
        vector[MaxObs] HThisPad;
        vector[MaxObs] MuObsPad;
        matrix[MaxObs, MaxObs] SigmaObsPad;

        NThis = NObs[ISubj];
        MuFull = Alpha + BetaBaseline * BaselineBdi[ISubj] + Treatment[ISubj] * Delta;

        for (J in 1:MaxObs) {
            HThisPad[J] = 0;
            MuObsPad[J] = 0;
            for (K in 1:MaxObs) {
                SigmaObsPad[J, K] = 0;
            }
        }

        if (NThis > 0) {
            for (J in 1:NThis) {
                HThisPad[J] = HObsPad[ISubj, J];
                MuObsPad[J] = MuFull[ObsIndex[ISubj, J]];
            }

            for (J in 1:NThis) {
                for (K in 1:NThis) {
                    SigmaObsPad[J, K] = Sigma[ObsIndex[ISubj, J], ObsIndex[ISubj, K]];
                }
            }

            target += SubjectLogJacobian[ISubj];
            target += multi_normal_lpdf(
                segment(HThisPad, 1, NThis) |
                segment(MuObsPad, 1, NThis),
                block(SigmaObsPad, 1, 1, NThis, NThis)
            );
        }
    }
}
generated quantities {
    vector[NSubjects] LogLik;

    for (ISubj in 1:NSubjects) {
        int NThis;
        vector[TVisits] MuFull;
        vector[MaxObs] HThisPad;
        vector[MaxObs] MuObsPad;
        matrix[MaxObs, MaxObs] SigmaObsPad;

        NThis = NObs[ISubj];
        MuFull = Alpha + BetaBaseline * BaselineBdi[ISubj] + Treatment[ISubj] * Delta;

        for (J in 1:MaxObs) {
            HThisPad[J] = 0;
            MuObsPad[J] = 0;
            for (K in 1:MaxObs) {
                SigmaObsPad[J, K] = 0;
            }
        }

        if (NThis > 0) {
            for (J in 1:NThis) {
                HThisPad[J] = HObsPad[ISubj, J];
                MuObsPad[J] = MuFull[ObsIndex[ISubj, J]];
            }

            for (J in 1:NThis) {
                for (K in 1:NThis) {
                    SigmaObsPad[J, K] = Sigma[ObsIndex[ISubj, J], ObsIndex[ISubj, K]];
                }
            }

            LogLik[ISubj] = SubjectLogJacobian[ISubj] + multi_normal_lpdf(
                segment(HThisPad, 1, NThis) |
                segment(MuObsPad, 1, NThis),
                block(SigmaObsPad, 1, 1, NThis, NThis)
            );
        } else {
            LogLik[ISubj] = 0;
        }
    }
}
"

MixedBoundaryLongitudinal <- "
data {
    int<lower=1> NSubjects;
    int<lower=1> TVisits;
    int<lower=1> MaxObs;
    array[NSubjects] int<lower=0, upper=1> Treatment;
    array[NSubjects] int<lower=0, upper=MaxObs> NObs;
    array[NSubjects, MaxObs] int<lower=1, upper=TVisits> ObsIndex;
    vector[NSubjects] BaselineBdi;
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
        vector[NSubjects] SubjectLogJacobian;
}
parameters {
    vector[TVisits] Alpha;
    vector[TVisits] Delta;
    vector<lower=0>[TVisits] SigmaScale;
    cholesky_factor_corr[TVisits] LCorr;
    vector[TVisits] BetaBaseline;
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
    target += normal_lpdf(Alpha | 0, 100);
    target += normal_lpdf(Delta | 0, 100);
    target += normal_lpdf(BetaBaseline | 0, 100);
    target += student_t_lpdf(SigmaScale | 3, 0, 10)
              - num_elements(SigmaScale) * student_t_lccdf(0 | 3, 0, 10);
    target += lkj_corr_cholesky_lpdf(LCorr | 1);

    if (TotalLowerObserved == 0) {
        target += normal_lpdf(HLower[1] | LowerThreshold - 1, 1)
                  - normal_lcdf(LowerThreshold | LowerThreshold - 1, 1);
    }

    if (TotalUpperObserved == 0) {
        target += normal_lpdf(HUpper[1] | UpperThreshold + 1, 1)
                  - normal_lccdf(UpperThreshold | UpperThreshold + 1, 1);
    }

    for (ISubj in 1:NSubjects) {
        int NThis;
        vector[TVisits] MuFull;
        vector[MaxObs] HThisPad;
        vector[MaxObs] MuObsPad;
        matrix[MaxObs, MaxObs] SigmaObsPad;

        NThis = NObs[ISubj];
        MuFull = Alpha + BetaBaseline * BaselineBdi[ISubj] + Treatment[ISubj] * Delta;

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

            target += SubjectLogJacobian[ISubj];
            target += multi_normal_lpdf(
                segment(HThisPad, 1, NThis) |
                segment(MuObsPad, 1, NThis),
                block(SigmaObsPad, 1, 1, NThis, NThis)
            );
        }
    }
}
"

if (!exists(".StanModelCache", envir = .GlobalEnv)) {
  .StanModelCache <- new.env(parent = emptyenv())
}

GetCompiledStanModel <- function(ModelName, ModelCode, ForceRecompile = FALSE, Quiet = TRUE) {
  CacheExists <- exists(ModelName, envir = .StanModelCache, inherits = FALSE)
  
  if (CacheExists && !ForceRecompile) {
    CacheEntry <- get(ModelName, envir = .StanModelCache, inherits = FALSE)
    
    if (identical(CacheEntry$Code, ModelCode)) {
      message("Reusing compiled Stan model: ", ModelName)
      return(CacheEntry$Model)
    }
  }
  
  StanFile <- write_stan_file(
    code = ModelCode,
    dir = getOption("cmdstanr_write_stan_file_dir")
  )
  
  CompiledModel <- cmdstan_model(
    stan_file = StanFile,
    compile = TRUE,
    quiet = Quiet
  )
  
  assign(
    x = ModelName,
    value = list(
      Code = ModelCode,
      Model = CompiledModel
    ),
    envir = .StanModelCache
  )
  
  message("Compiled Stan model: ", ModelName)
  CompiledModel
}

GaussianModel <- GetCompiledStanModel(
  ModelName = "GaussianLongitudinal",
  ModelCode = GaussianLongitudinal
)

ContinuousBoundedModel <- GetCompiledStanModel(
  ModelName = "ContinuousBoundedLongitudinal",
  ModelCode = ContinuousBoundedLongitudinal,
  ForceRecompile = TRUE
)

MixedModel <- GetCompiledStanModel(
  ModelName = "MixedBoundaryLongitudinal",
  ModelCode = MixedBoundaryLongitudinal,
  ForceRecompile = TRUE
)

GaussianFit <- GaussianModel$sample(
  data = GaussianStanData,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  refresh = 100
)

ContinuousBoundedFit <- ContinuousBoundedModel$sample(
  data = ContinuousBoundedStanData,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  refresh = 100
)

MixedFit <- MixedModel$sample(
  data = MixedStanData,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.95,
  refresh = 100
)

BridgeDir <- file.path(getwd(), "BtheB_BridgeSampling")
dir.create(BridgeDir, recursive = TRUE, showWarnings = FALSE)

RunBridgeModel <- function(FitObject, ModelName) {
  BridgeObject <- bridgesampling::bridge_sampler(
    samples = FitObject,
    method = "normal",
    repetitions = 1,
    cores = 1,
    use_neff = TRUE,
    silent = FALSE,
    verbose = TRUE
  )
  
  BridgeLogMl <- logml(BridgeObject)
  
  writeLines(
    capture.output(print(BridgeObject)),
    con = file.path(BridgeDir, paste0("BtheB_", ModelName, "_BridgeObject.txt"))
  )
  
  writeLines(
    paste("Log marginal likelihood:", BridgeLogMl),
    con = file.path(BridgeDir, paste0("BtheB_", ModelName, "_BridgeLogMl.txt"))
  )
  
  list(
    Bridge = BridgeObject,
    LogMl = BridgeLogMl
  )
}

BridgeGaussian <- RunBridgeModel(
  FitObject = GaussianFit,
  ModelName = "Gaussian"
)

BridgeContinuousBounded <- RunBridgeModel(
  FitObject = ContinuousBoundedFit,
  ModelName = "ContinuousBounded"
)

BridgeMixedBoundary <- RunBridgeModel(
  FitObject = MixedFit,
  ModelName = "MixedBoundary"
)

BridgeLogMlTable <- data.frame(
  Model = c("Gaussian", "ContinuousBounded", "MixedBoundary"),
  LogMl = c(
    BridgeGaussian$LogMl,
    BridgeContinuousBounded$LogMl,
    BridgeMixedBoundary$LogMl
  )
)

BridgePostProb <- bridgesampling::post_prob(
  BridgeGaussian$Bridge,
  BridgeContinuousBounded$Bridge,
  BridgeMixedBoundary$Bridge,
  model_names = c("Gaussian", "ContinuousBounded", "MixedBoundary")
)

write.csv(
  BridgeLogMlTable,
  file = file.path(BridgeDir, "BtheB_BridgeLogMl.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(print(BridgePostProb)),
  con = file.path(BridgeDir, "BtheB_BridgePosteriorProbabilities.txt")
)

print(BridgeLogMlTable)
print(BridgePostProb)

print(GaussianFit$summary(c("Alpha", "Delta", "BetaBaseline", "SigmaScale")))
print(ContinuousBoundedFit$summary(c("Alpha", "Delta", "BetaBaseline", "SigmaScale")))
print(MixedFit$summary(c("Alpha", "Delta", "BetaBaseline", "SigmaScale")))

GetLooFromGeneratedLogLik <- function(FitObject, NObs) {
  LogLikArray <- posterior::as_draws_array(FitObject$draws("LogLik"))
  LogLikMatrix <- posterior::as_draws_matrix(FitObject$draws("LogLik"))
  
  KeepSubjects <- which(NObs > 0L)
  
  if (length(KeepSubjects) == 0) {
    stop("No subjects with observed post-baseline data were found.")
  }
  
  LogLikMatrix <- LogLikMatrix[, KeepSubjects, drop = FALSE]
  
  NIterations <- dim(LogLikArray)[1]
  NChains <- dim(LogLikArray)[2]
  ChainId <- rep(seq_len(NChains), each = NIterations)
  
  RelEff <- loo::relative_eff(exp(LogLikMatrix), chain_id = ChainId)
  loo::loo(LogLikMatrix, r_eff = RelEff)
}

ComputeMixedObservedLogLikSubject <- function(
    YSubject,
    MuSubject,
    SigmaSubject,
    LowerBound,
    UpperBound,
    LowerThreshold,
    UpperThreshold,
    MvtnormAlgorithm
) {
  ObservedMask <- !is.na(YSubject)
  
  if (!any(ObservedMask)) {
    return(0)
  }
  
  YObserved <- YSubject[ObservedMask]
  MuObserved <- MuSubject[ObservedMask]
  SigmaObserved <- SigmaSubject[ObservedMask, ObservedMask, drop = FALSE]
  
  LowerMask <- YObserved == LowerBound
  UpperMask <- YObserved == UpperBound
  InteriorMask <- (!LowerMask) & (!UpperMask)
  
  InteriorIndices <- which(InteriorMask)
  LowerIndices <- which(LowerMask)
  UpperIndices <- which(UpperMask)
  BoundaryIndices <- c(LowerIndices, UpperIndices)
  
  NLower <- length(LowerIndices)
  NUpper <- length(UpperIndices)
  
  if (length(InteriorIndices) == 0) {
    BoundaryMean <- MuObserved[BoundaryIndices]
    BoundarySigma <- StabilizeCovariance(SigmaObserved[BoundaryIndices, BoundaryIndices, drop = FALSE])
    
    LowerLimits <- c(rep(-Inf, NLower), rep(UpperThreshold, NUpper))
    UpperLimits <- c(rep(LowerThreshold, NLower), rep(Inf, NUpper))
    
    BoundaryProbability <- as.numeric(
      mvtnorm::pmvnorm(
        lower = LowerLimits,
        upper = UpperLimits,
        mean = BoundaryMean,
        sigma = BoundarySigma,
        algorithm = MvtnormAlgorithm,
        keepAttr = FALSE
      )
    )
    
    BoundaryProbability <- max(BoundaryProbability, .Machine$double.xmin)
    return(log(BoundaryProbability))
  }
  
  HInterior <- vapply(
    YObserved[InteriorIndices],
    FUN = MakeInteriorH,
    FUN.VALUE = numeric(1),
    LowerBound = LowerBound,
    UpperBound = UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold
  )
  
  MuInterior <- MuObserved[InteriorIndices]
  SigmaInterior <- StabilizeCovariance(SigmaObserved[InteriorIndices, InteriorIndices, drop = FALSE])
  
  LogDensityInterior <- mvtnorm::dmvnorm(
    x = HInterior,
    mean = MuInterior,
    sigma = SigmaInterior,
    log = TRUE
  )
  
  LogJacobian <- ComputeInteriorLogJacobian(
    HVec = HInterior,
    LowerBound = LowerBound,
    UpperBound = UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold
  )
  
  if (length(BoundaryIndices) == 0) {
    return(LogDensityInterior + LogJacobian)
  }
  
  MuBoundary <- MuObserved[BoundaryIndices]
  SigmaBoundary <- StabilizeCovariance(SigmaObserved[BoundaryIndices, BoundaryIndices, drop = FALSE])
  SigmaBoundaryInterior <- SigmaObserved[BoundaryIndices, InteriorIndices, drop = FALSE]
  SigmaInteriorBoundary <- SigmaObserved[InteriorIndices, BoundaryIndices, drop = FALSE]
  
  SolveShift <- solve(SigmaInterior, HInterior - MuInterior)
  SolveCross <- solve(SigmaInterior, SigmaInteriorBoundary)
  
  ConditionalMean <- as.numeric(MuBoundary + SigmaBoundaryInterior %*% SolveShift)
  ConditionalSigma <- StabilizeCovariance(
    SigmaBoundary - SigmaBoundaryInterior %*% SolveCross
  )
  
  LowerLimits <- c(rep(-Inf, NLower), rep(UpperThreshold, NUpper))
  UpperLimits <- c(rep(LowerThreshold, NLower), rep(Inf, NUpper))
  
  BoundaryProbability <- as.numeric(
    mvtnorm::pmvnorm(
      lower = LowerLimits,
      upper = UpperLimits,
      mean = ConditionalMean,
      sigma = ConditionalSigma,
      algorithm = MvtnormAlgorithm,
      keepAttr = FALSE
    )
  )
  
  BoundaryProbability <- max(BoundaryProbability, .Machine$double.xmin)
  
  LogDensityInterior + LogJacobian + log(BoundaryProbability)
}

GetMixedObservedLogLikMatrix <- function(
    FitObject,
    YMat,
    Treatment,
    BaselineBdi,
    LowerBound,
    UpperBound,
    LowerThreshold,
    UpperThreshold,
    MaxPts = 50000,
    AbsEps = 1e-08
) {
  AlphaDraws <- posterior::as_draws_matrix(FitObject$draws("Alpha"))
  DeltaDraws <- posterior::as_draws_matrix(FitObject$draws("Delta"))
  BetaBaselineDraws <- posterior::as_draws_matrix(FitObject$draws("BetaBaseline"))
  SigmaDraws <- posterior::as_draws_matrix(FitObject$draws("Sigma"))
  DrawArray <- posterior::as_draws_array(FitObject$draws("Alpha"))
  
  NIterations <- dim(DrawArray)[1]
  NChains <- dim(DrawArray)[2]
  NSavedDraws <- nrow(AlphaDraws)
  NSubjects <- nrow(YMat)
  TVisits <- ncol(YMat)
  
  SigmaNameMatrix <- matrix("", nrow = TVisits, ncol = TVisits)
  
  for (IRow in seq_len(TVisits)) {
    for (ICol in seq_len(TVisits)) {
      SigmaNameMatrix[IRow, ICol] <- paste0("Sigma[", IRow, ",", ICol, "]")
    }
  }
  
  MvtnormAlgorithm <- mvtnorm::GenzBretz(
    maxpts = MaxPts,
    abseps = AbsEps,
    releps = 0
  )
  
  LogLikMatrix <- matrix(NA_real_, nrow = NSavedDraws, ncol = NSubjects)
  ProgressBar <- txtProgressBar(min = 0, max = NSavedDraws, style = 3)
  
  for (IDraw in seq_len(NSavedDraws)) {
    AlphaDraw <- as.numeric(AlphaDraws[IDraw, ])
    DeltaDraw <- as.numeric(DeltaDraws[IDraw, ])
    BetaBaselineDraw <- as.numeric(BetaBaselineDraws[IDraw, ])
    
    SigmaDraw <- matrix(NA_real_, nrow = TVisits, ncol = TVisits)
    
    for (IRow in seq_len(TVisits)) {
      for (ICol in seq_len(TVisits)) {
        SigmaDraw[IRow, ICol] <- SigmaDraws[IDraw, SigmaNameMatrix[IRow, ICol]]
      }
    }
    
    SigmaDraw <- StabilizeCovariance(SigmaDraw)
    
    for (ISubj in seq_len(NSubjects)) {
      MuSubject <- AlphaDraw + BetaBaselineDraw * BaselineBdi[ISubj] + Treatment[ISubj] * DeltaDraw
      
      LogLikMatrix[IDraw, ISubj] <- ComputeMixedObservedLogLikSubject(
        YSubject = YMat[ISubj, ],
        MuSubject = MuSubject,
        SigmaSubject = SigmaDraw,
        LowerBound = LowerBound,
        UpperBound = UpperBound,
        LowerThreshold = LowerThreshold,
        UpperThreshold = UpperThreshold,
        MvtnormAlgorithm = MvtnormAlgorithm
      )
    }
    
    setTxtProgressBar(ProgressBar, IDraw)
  }
  
  close(ProgressBar)
  
  ChainId <- rep(seq_len(NChains), each = NIterations)
  
  list(
    LogLikMatrix = LogLikMatrix,
    ChainId = ChainId
  )
}

GetMixedObservedLoo <- function(
    FitObject,
    YMat,
    Treatment,
    BaselineBdi,
    LowerBound,
    UpperBound,
    LowerThreshold,
    UpperThreshold,
    MaxPts = 50000,
    AbsEps = 1e-08
) {
  LogLikObject <- GetMixedObservedLogLikMatrix(
    FitObject = FitObject,
    YMat = YMat,
    Treatment = Treatment,
    BaselineBdi = BaselineBdi,
    LowerBound = LowerBound,
    UpperBound = UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold,
    MaxPts = MaxPts,
    AbsEps = AbsEps
  )
  
  KeepSubjects <- which(rowSums(!is.na(YMat)) > 0L)
  LogLikMatrix <- LogLikObject$LogLikMatrix[, KeepSubjects, drop = FALSE]
  
  RelEff <- loo::relative_eff(
    exp(LogLikMatrix),
    chain_id = LogLikObject$ChainId
  )
  
  loo::loo(LogLikMatrix, r_eff = RelEff)
}

GaussianLoo <- GetLooFromGeneratedLogLik(
  FitObject = GaussianFit,
  NObs = NObs
)

ContinuousBoundedLoo <- GetLooFromGeneratedLogLik(
  FitObject = ContinuousBoundedFit,
  NObs = NObs
)

MixedLoo <- GetMixedObservedLoo(
  FitObject = MixedFit,
  YMat = YMat,
  Treatment = Treatment,
  BaselineBdi = BaselineBdi,
  LowerBound = LowerBound,
  UpperBound = UpperBound,
  LowerThreshold = LowerThreshold,
  UpperThreshold = UpperThreshold,
  MaxPts = 50000,
  AbsEps = 1e-08
)

print(GaussianLoo)
print(ContinuousBoundedLoo)
print(MixedLoo)

print(loo::loo_compare(list(
  MixedBoundary = MixedLoo,
  ContinuousBounded = ContinuousBoundedLoo,
  Gaussian = GaussianLoo
)))

# ==============================
# RBMI application analysis
# ==============================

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
    BetaBaselineDraws = posterior::as_draws_matrix(FitObject$draws("BetaBaseline")),
    DeltaDraws = posterior::as_draws_matrix(FitObject$draws("Delta")),
    SigmaArray = ExtractSigmaArray(FitObject, TVisits = TVisits)
  )
}

ExtractObservedLatentArray <- function(FitObject, StanData, TVisits) {
  AlphaDraws <- posterior::as_draws_matrix(FitObject$draws("Alpha"))
  NSavedDraws <- nrow(AlphaDraws)
  NSubjects <- length(StanData$NObs)
  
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

BuildApplicationTriggerInfo <- function(YMat, VisitInfoModel, GroupLevels, Treatment) {
  NSubjects <- nrow(YMat)
  TVisits <- ncol(YMat)
  
  TriggerVec <- rep(TVisits + 1L, NSubjects)
  LastObservedVisitVec <- integer(NSubjects)
  PreTriggerMask <- matrix(FALSE, nrow = NSubjects, ncol = TVisits)
  PostTriggerMask <- matrix(FALSE, nrow = NSubjects, ncol = TVisits)
  
  for (ISubj in seq_len(NSubjects)) {
    CandidateMissing <- is.na(YMat[ISubj, ])
    ObservedIndex <- which(!CandidateMissing)
    
    if (length(ObservedIndex) == 0) {
      LastObservedVisit <- 0L
      TriggerValue <- 1L
    } else {
      LastObservedVisit <- max(ObservedIndex)
      TriggerValue <- if (LastObservedVisit < TVisits) LastObservedVisit + 1L else TVisits + 1L
    }
    
    ThisPostTriggerMask <- CandidateMissing & (seq_len(TVisits) >= TriggerValue)
    ThisPreTriggerMask <- CandidateMissing & !ThisPostTriggerMask
    
    TriggerVec[ISubj] <- TriggerValue
    LastObservedVisitVec[ISubj] <- LastObservedVisit
    PreTriggerMask[ISubj, ] <- ThisPreTriggerMask
    PostTriggerMask[ISubj, ] <- ThisPostTriggerMask
  }
  
  TriggerSubjectTable <- data.frame(
    SubjectId = seq_len(NSubjects),
    Treatment = Treatment,
    TreatmentLabel = ifelse(Treatment == 0L, GroupLevels[1], GroupLevels[2]),
    LastObservedVisit = LastObservedVisitVec,
    TriggerVisit = TriggerVec,
    HasEarlyTail = TriggerVec <= TVisits,
    AllPostBaselineMissing = LastObservedVisitVec == 0L,
    stringsAsFactors = FALSE
  )
  
  TriggerSummary <- TriggerSubjectTable %>%
    group_by(TreatmentLabel) %>%
    summarise(
      NSubjects = n(),
      NWithEarlyTail = sum(HasEarlyTail),
      PropWithEarlyTail = mean(HasEarlyTail),
      NAllPostBaselineMissing = sum(AllPostBaselineMissing),
      PropAllPostBaselineMissing = mean(AllPostBaselineMissing),
      .groups = "drop"
    )
  
  list(
    TriggerVec = TriggerVec,
    LastObservedVisitVec = LastObservedVisitVec,
    PreTriggerMask = PreTriggerMask,
    PostTriggerMask = PostTriggerMask,
    TriggerSubjectTable = TriggerSubjectTable,
    TriggerSummary = TriggerSummary
  )
}

BuildConditionalGaussian <- function(MuVec, SigmaMat, TargetIndex, ConditioningIndex, ConditioningValues) {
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
  
  SigmaConditioning <- StabilizeCovariance(SigmaMat[ConditioningIndex, ConditioningIndex, drop = FALSE])
  SigmaTargetConditioning <- SigmaMat[TargetIndex, ConditioningIndex, drop = FALSE]
  SigmaConditioningTarget <- SigmaMat[ConditioningIndex, TargetIndex, drop = FALSE]
  SigmaTarget <- SigmaMat[TargetIndex, TargetIndex, drop = FALSE]
  
  MeanVec <- MuVec[TargetIndex] + SigmaTargetConditioning %*% solve(
    SigmaConditioning,
    ConditioningValues - MuVec[ConditioningIndex]
  )
  
  CovarianceMat <- SigmaTarget - SigmaTargetConditioning %*% solve(SigmaConditioning, SigmaConditioningTarget)
  
  list(
    Mean = as.numeric(MeanVec),
    Covariance = StabilizeCovariance(CovarianceMat)
  )
}

DrawGaussianVector <- function(MeanVec, CovarianceMat) {
  if (length(MeanVec) == 0) {
    return(numeric(0))
  }
  
  if (length(MeanVec) == 1) {
    return(stats::rnorm(1, mean = MeanVec[1], sd = sqrt(max(CovarianceMat[1, 1], 1e-12))))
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
    SigmaConditioning <- StabilizeCovariance(SigmaMat[ConditioningIndex, ConditioningIndex, drop = FALSE])
    
    MeanVec <- MuReference[TargetIndex] + SigmaTargetConditioning %*% solve(
      SigmaConditioning,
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

BuildCompletedDataLong <- function(CompletedYMat, Treatment, BaselineBdi, VisitInfoModel, GroupLevels) {
  NSubjects <- nrow(CompletedYMat)
  TVisits <- ncol(CompletedYMat)
  
  data.frame(
    SubjectId = factor(rep(seq_len(NSubjects), each = TVisits)),
    Visit = rep(seq_len(TVisits), times = NSubjects),
    VisitFactor = factor(
      rep(paste0("V", seq_len(TVisits)), times = NSubjects),
      levels = paste0("V", seq_len(TVisits))
    ),
    VisitLabel = rep(VisitInfoModel$VisitLabel, times = NSubjects),
    VisitMonth = rep(VisitInfoModel$VisitMonth, times = NSubjects),
    BaselineBdi = rep(BaselineBdi, each = TVisits),
    Treatment = rep(Treatment, each = TVisits),
    TreatmentLabel = factor(
      rep(ifelse(Treatment == 0L, GroupLevels[1], GroupLevels[2]), each = TVisits),
      levels = GroupLevels
    ),
    TreatmentBtheB = rep(as.numeric(Treatment == 1L), each = TVisits),
    Bdi = as.vector(t(CompletedYMat))
  )
}

GetSingleCoefficientName <- function(CandidateNames, AvailableNames, Description) {
  MatchingNames <- intersect(CandidateNames, AvailableNames)
  
  if (length(MatchingNames) != 1L) {
    stop(paste("Could not uniquely identify coefficient for", Description))
  }
  
  MatchingNames
}

ComputeTwoTermVariance <- function(VcovMat, Name1, Name2) {
  VcovMat[Name1, Name1] + VcovMat[Name2, Name2] + 2 * VcovMat[Name1, Name2]
}

FitCompletedDataMmrm <- function(CompletedDataLong) {
  MmrmFit <- try(
    nlme::gls(
      Bdi ~ 0 + VisitFactor + VisitFactor:BaselineBdi + VisitFactor:TreatmentBtheB,
      data = CompletedDataLong,
      correlation = nlme::corSymm(form = ~ Visit | SubjectId),
      weights = nlme::varIdent(form = ~ 1 | VisitFactor),
      method = "REML"
    ),
    silent = TRUE
  )
  
  if (inherits(MmrmFit, "try-error")) {
    stop("MMRM fit failed for one imputed dataset.")
  }
  
  MmrmFit
}

ComputeCompletedDataMmrmSummaries <- function(CompletedYMat, Treatment, BaselineBdi, VisitInfoModel, GroupLevels) {
  CompletedDataLong <- BuildCompletedDataLong(
    CompletedYMat = CompletedYMat,
    Treatment = Treatment,
    BaselineBdi = BaselineBdi,
    VisitInfoModel = VisitInfoModel,
    GroupLevels = GroupLevels
  )
  
  MmrmFit <- FitCompletedDataMmrm(CompletedDataLong)
  
  CoefVec <- stats::coef(MmrmFit)
  VcovMat <- stats::vcov(MmrmFit)
  
  TVisits <- nrow(VisitInfoModel)
  MeanRows <- vector("list", 2L * TVisits)
  ContrastRows <- vector("list", TVisits)
  MeanCounter <- 1L
  
  for (IVisit in seq_len(TVisits)) {
    VisitLevel <- paste0("V", IVisit)
    
    MainTerm <- GetSingleCoefficientName(
      CandidateNames = c(
        paste0("VisitFactor", VisitLevel)
      ),
      AvailableNames = names(CoefVec),
      Description = paste("visit main effect at", VisitLevel)
    )
    
    TreatTerm <- GetSingleCoefficientName(
      CandidateNames = c(
        paste0("VisitFactor", VisitLevel, ":TreatmentBtheB"),
        paste0("TreatmentBtheB:VisitFactor", VisitLevel)
      ),
      AvailableNames = names(CoefVec),
      Description = paste("treatment effect at", VisitLevel)
    )
    
    TauEstimate <- unname(CoefVec[MainTerm])
    TauWithinVar <- unname(VcovMat[MainTerm, MainTerm])
    
    BtheBEstimate <- unname(CoefVec[MainTerm] + CoefVec[TreatTerm])
    BtheBWithinVar <- unname(ComputeTwoTermVariance(VcovMat, MainTerm, TreatTerm))
    
    ContrastEstimate <- unname(CoefVec[TreatTerm])
    ContrastWithinVar <- unname(VcovMat[TreatTerm, TreatTerm])
    
    MeanRows[[MeanCounter]] <- data.frame(
      Treatment = 0L,
      Visit = IVisit,
      Estimate = TauEstimate,
      WithinVar = TauWithinVar,
      stringsAsFactors = FALSE
    )
    MeanCounter <- MeanCounter + 1L
    
    MeanRows[[MeanCounter]] <- data.frame(
      Treatment = 1L,
      Visit = IVisit,
      Estimate = BtheBEstimate,
      WithinVar = BtheBWithinVar,
      stringsAsFactors = FALSE
    )
    MeanCounter <- MeanCounter + 1L
    
    ContrastRows[[IVisit]] <- data.frame(
      Visit = IVisit,
      Estimate = ContrastEstimate,
      WithinVar = ContrastWithinVar,
      stringsAsFactors = FALSE
    )
  }
  
  list(
    MeanTable = bind_rows(MeanRows),
    ContrastTable = bind_rows(ContrastRows)
  )
}

MakeRuleLabel <- function(RuleName) {
  dplyr::case_when(
    RuleName == "MAR" ~ "MAR",
    RuleName == "WJ2R_50" ~ "WJ2R(0.50)",
    RuleName == "J2R" ~ "J2R",
    RuleName == "CR" ~ "CR",
    TRUE ~ RuleName
  )
}

MakeTreatmentLabel <- function(TreatmentValue, GroupLevels) {
  ifelse(TreatmentValue == 0L, GroupLevels[1], GroupLevels[2])
}

BuildPosteriorSummary <- function(DrawTable, GroupNames) {
  DrawTable %>%
    group_by(across(all_of(GroupNames))) %>%
    summarise(
      PosteriorMean = mean(Estimate),
      PosteriorSd = stats::sd(Estimate),
      Q025 = as.numeric(stats::quantile(Estimate, probs = 0.025)),
      Q975 = as.numeric(stats::quantile(Estimate, probs = 0.975)),
      .groups = "drop"
    )
}

CombineRubinScalar <- function(EstimateVec, WithinVarVec) {
  MImputations <- length(EstimateVec)
  QBar <- mean(EstimateVec)
  UBar <- mean(WithinVarVec)
  BVar <- if (MImputations > 1L) stats::var(EstimateVec) else 0
  
  TotalVar <- UBar + (1 + 1 / MImputations) * BVar
  TotalSe <- sqrt(TotalVar)
  
  if (MImputations <= 1L || BVar < 1e-12) {
    DegreesFreedom <- Inf
    CriticalValue <- stats::qnorm(0.975)
  } else {
    DegreesFreedom <- (MImputations - 1) * (1 + UBar / ((1 + 1 / MImputations) * BVar))^2
    CriticalValue <- stats::qt(0.975, df = DegreesFreedom)
  }
  
  data.frame(
    Estimate = QBar,
    Se = TotalSe,
    Lower = QBar - CriticalValue * TotalSe,
    Upper = QBar + CriticalValue * TotalSe,
    Df = DegreesFreedom,
    M = MImputations,
    UBar = UBar,
    BVar = BVar,
    stringsAsFactors = FALSE
  )
}

BuildRubinSummary <- function(DrawTable, GroupNames, RubinDrawIndex) {
  RubinTable <- DrawTable %>%
    filter(Draw %in% RubinDrawIndex)
  
  SplitFactor <- interaction(RubinTable[, GroupNames], drop = TRUE, lex.order = TRUE)
  SplitList <- split(RubinTable, SplitFactor)
  
  bind_rows(
    lapply(
      SplitList,
      function(DataObj) {
        GroupValues <- DataObj[1, GroupNames, drop = FALSE]
        RubinStats <- CombineRubinScalar(
          EstimateVec = DataObj$Estimate,
          WithinVarVec = DataObj$WithinVar
        )
        cbind(GroupValues, RubinStats)
      }
    )
  )
}

RunApplicationRbmiAnalysis <- function(MixedFit, MixedStanData, YMat, Treatment, BaselineBdi, VisitInfoModel, LowerBound, UpperBound, LowerThreshold, UpperThreshold, GroupLevels, DrawStep = 1L, NumberImputations = 50L) {
  RuleList <- list(
    list(Name = "MAR", Rule = "MAR"),
    list(Name = "WJ2R_50", Rule = "WJ2R", Omega = 0.50),
    list(Name = "J2R", Rule = "J2R"),
    list(Name = "CR", Rule = "CR")
  )
  
  CoreDraws <- ExtractCoreDraws(
    FitObject = MixedFit,
    TVisits = ncol(YMat)
  )
  
  ObservedLatentArray <- ExtractObservedLatentArray(
    FitObject = MixedFit,
    StanData = MixedStanData,
    TVisits = ncol(YMat)
  )
  
  TriggerInfo <- BuildApplicationTriggerInfo(
    YMat = YMat,
    VisitInfoModel = VisitInfoModel,
    GroupLevels = GroupLevels,
    Treatment = Treatment
  )
  
  PosteriorDrawIndex <- seq(1L, nrow(CoreDraws$AlphaDraws), by = DrawStep)
  
  MiDrawIndex <- PosteriorDrawIndex[
    unique(round(seq(1, length(PosteriorDrawIndex), length.out = NumberImputations)))
  ]
  
  RubinDrawIndex <- MiDrawIndex
  
  MeanDrawRows <- vector("list", length(RuleList) * length(MiDrawIndex))
  ContrastDrawRows <- vector("list", length(RuleList) * length(MiDrawIndex))
  MeanCounter <- 1L
  ContrastCounter <- 1L
  
  ProgressBar <- txtProgressBar(min = 0, max = length(RuleList) * length(MiDrawIndex), style = 3)
  ProgressCounter <- 0L
  
  for (IRule in seq_along(RuleList)) {
    RuleObject <- RuleList[[IRule]]
    
    for (IDraw in MiDrawIndex) {
      CompletedYMat <- matrix(NA_real_, nrow = nrow(YMat), ncol = ncol(YMat))
      AlphaVec <- as.numeric(CoreDraws$AlphaDraws[IDraw, ])
      DeltaVec <- as.numeric(CoreDraws$DeltaDraws[IDraw, ])
      SigmaMat <- CoreDraws$SigmaArray[IDraw, , ]
      BetaBaselineVec <- as.numeric(CoreDraws$BetaBaselineDraws[IDraw, ])
      
      
      for (ISubj in seq_len(nrow(YMat))) {
        SubjectAlphaVec <- AlphaVec + BetaBaselineVec * BaselineBdi[ISubj]
        CompletedLatentVec <- CompleteSubjectLatentUnderRule(
          AlphaVec = SubjectAlphaVec,
          DeltaVec = DeltaVec,
          SigmaMat = SigmaMat,
          TreatmentValue = Treatment[ISubj],
          ObservedLatentVec = ObservedLatentArray[IDraw, ISubj, ],
          PreTriggerIndex = which(TriggerInfo$PreTriggerMask[ISubj, ]),
          PostTriggerIndex = which(TriggerInfo$PostTriggerMask[ISubj, ]),
          SensitivityRule = RuleObject
        )
        
        for (IVisit in seq_len(ncol(YMat))) {
          CompletedYMat[ISubj, IVisit] <- MapLatentToObserved(
            HValue = CompletedLatentVec[IVisit],
            LowerBound = LowerBound,
            UpperBound = UpperBound,
            LowerThreshold = LowerThreshold,
            UpperThreshold = UpperThreshold
          )
        }
      }
      
      SummaryList <- ComputeCompletedDataMmrmSummaries(
        CompletedYMat = CompletedYMat,
        Treatment = Treatment,
        BaselineBdi = BaselineBdi,
        VisitInfoModel = VisitInfoModel,
        GroupLevels = GroupLevels
      )
      
      MeanDrawRows[[MeanCounter]] <- SummaryList$MeanTable %>%
        mutate(
          Rule = RuleObject$Name,
          Draw = IDraw
        )
      MeanCounter <- MeanCounter + 1L
      
      ContrastDrawRows[[ContrastCounter]] <- SummaryList$ContrastTable %>%
        mutate(
          Rule = RuleObject$Name,
          Draw = IDraw
        )
      ContrastCounter <- ContrastCounter + 1L
      
      ProgressCounter <- ProgressCounter + 1L
      setTxtProgressBar(ProgressBar, ProgressCounter)
    }
  }
  
  close(ProgressBar)
  
  MeanDrawTable <- bind_rows(MeanDrawRows) %>%
    left_join(
      VisitInfoModel %>%
        mutate(Visit = seq_len(n())),
      by = "Visit"
    ) %>%
    mutate(
      RuleLabel = MakeRuleLabel(Rule),
      TreatmentLabel = MakeTreatmentLabel(.data$Treatment, GroupLevels)
    )
  
  ContrastDrawTable <- bind_rows(ContrastDrawRows) %>%
    left_join(
      VisitInfoModel %>%
        mutate(Visit = seq_len(n())),
      by = "Visit"
    ) %>%
    mutate(
      RuleLabel = MakeRuleLabel(Rule)
    )
  
  MiMeanSummary <- BuildPosteriorSummary(
    DrawTable = MeanDrawTable,
    GroupNames = c("Rule", "RuleLabel", "Treatment", "TreatmentLabel", "Visit", "VisitLabel", "VisitMonth")
  ) %>%
    arrange(match(Rule, c("MAR", "WJ2R_50", "J2R", "CR")), Treatment, Visit)
  
  MiContrastSummary <- BuildPosteriorSummary(
    DrawTable = ContrastDrawTable,
    GroupNames = c("Rule", "RuleLabel", "Visit", "VisitLabel", "VisitMonth")
  ) %>%
    arrange(match(Rule, c("MAR", "WJ2R_50", "J2R", "CR")), Visit)
  
  RubinMeanSummary <- BuildRubinSummary(
    DrawTable = MeanDrawTable,
    GroupNames = c("Rule", "RuleLabel", "Treatment", "TreatmentLabel", "Visit", "VisitLabel", "VisitMonth"),
    RubinDrawIndex = RubinDrawIndex
  ) %>%
    arrange(match(Rule, c("MAR", "WJ2R_50", "J2R", "CR")), Treatment, Visit)
  
  RubinContrastSummary <- BuildRubinSummary(
    DrawTable = ContrastDrawTable,
    GroupNames = c("Rule", "RuleLabel", "Visit", "VisitLabel", "VisitMonth"),
    RubinDrawIndex = RubinDrawIndex
  ) %>%
    arrange(match(Rule, c("MAR", "WJ2R_50", "J2R", "CR")), Visit)
  
  FinalVisit <- nrow(VisitInfoModel)
  
  MiFinalVisitSummary <- MiContrastSummary %>%
    filter(Visit == FinalVisit) %>%
    select(Rule, RuleLabel, VisitLabel, PosteriorMean, PosteriorSd, Q025, Q975)
  
  RubinFinalVisitSummary <- RubinContrastSummary %>%
    filter(Visit == FinalVisit) %>%
    select(Rule, RuleLabel, VisitLabel, Estimate, Se, Lower, Upper, Df, M)
  
  list(
    TriggerInfo = TriggerInfo,
    PosteriorDrawIndex = PosteriorDrawIndex,
    MiDrawIndex = MiDrawIndex,
    RubinDrawIndex = RubinDrawIndex,
    MeanDrawTable = MeanDrawTable,
    ContrastDrawTable = ContrastDrawTable,
    MiMeanSummary = MiMeanSummary,
    MiContrastSummary = MiContrastSummary,
    RubinMeanSummary = RubinMeanSummary,
    RubinContrastSummary = RubinContrastSummary,
    MiFinalVisitSummary = MiFinalVisitSummary,
    RubinFinalVisitSummary = RubinFinalVisitSummary
  )
}

ApplicationRbmiDir <- file.path(getwd(), "BtheB_RBMI")
dir.create(ApplicationRbmiDir, recursive = TRUE, showWarnings = FALSE)

RbmiResults <- RunApplicationRbmiAnalysis(
  MixedFit = MixedFit,
  MixedStanData = MixedStanData,
  YMat = YMat,
  Treatment = Treatment,
  BaselineBdi = BaselineBdi,
  VisitInfoModel = VisitInfoModel,
  LowerBound = LowerBound,
  UpperBound = UpperBound,
  LowerThreshold = LowerThreshold,
  UpperThreshold = UpperThreshold,
  GroupLevels = GroupLevels,
  DrawStep = 1L,
  NumberImputations = 50L
)

write.csv(RbmiResults$TriggerInfo$TriggerSubjectTable, file = file.path(ApplicationRbmiDir, "BtheB_RbmiTriggerSubjectTable.csv"), row.names = FALSE)
write.csv(RbmiResults$TriggerInfo$TriggerSummary, file = file.path(ApplicationRbmiDir, "BtheB_RbmiTriggerSummary.csv"), row.names = FALSE)

write.csv(RbmiResults$MiMeanSummary, file = file.path(ApplicationRbmiDir, "BtheB_RbmiMiMeanSummary.csv"), row.names = FALSE)
write.csv(RbmiResults$MiContrastSummary, file = file.path(ApplicationRbmiDir, "BtheB_RbmiMiContrastSummary.csv"), row.names = FALSE)
write.csv(RbmiResults$MiFinalVisitSummary, file = file.path(ApplicationRbmiDir, "BtheB_RbmiMiFinalVisitSummary.csv"), row.names = FALSE)

RubinFinalVisitLatex <- RbmiResults$RubinFinalVisitSummary %>%
  mutate(
    RuleLabel = factor(RuleLabel, levels = c("MAR", "WJ2R(0.50)", "J2R", "CR"))
  ) %>%
  arrange(RuleLabel) %>%
  transmute(
    Rule = as.character(RuleLabel),
    Visit = VisitLabel,
    Estimate = Estimate,
    Se = Se,
    Lower = Lower,
    Upper = Upper
  )

RubinFinalVisitXtable <- xtable(
  RubinFinalVisitLatex,
  caption = paste(
    "Application to the BtheB data: Rubin-combined summaries for the treatment-arm",
    "difference in mean BDI-II at the final scheduled visit under the RBMI",
    "sensitivity-analysis rules. The table reports the combined estimate",
    "(Estimate), standard error (SE), and 95\\% interval (Lower, Upper)."
  ),
  label = "tab:btheb-rbmi-final-visit"
)

align(RubinFinalVisitXtable) <- c("l", "l", "l", "r", "r", "r", "r")
digits(RubinFinalVisitXtable) <- c(0, 0, 0, 3, 3, 3, 3)

print(
  RubinFinalVisitXtable,
  file = file.path(ApplicationRbmiDir, "BtheB_RbmiRubinFinalVisitSummary.tex"),
  include.rownames = FALSE,
  floating = TRUE,
  table.placement = "htbp",
  sanitize.text.function = identity,
  comment = FALSE
)

write.csv(RbmiResults$RubinMeanSummary, file = file.path(ApplicationRbmiDir, "BtheB_RbmiRubinMeanSummary.csv"), row.names = FALSE)
write.csv(RbmiResults$RubinContrastSummary, file = file.path(ApplicationRbmiDir, "BtheB_RbmiRubinContrastSummary.csv"), row.names = FALSE)
write.csv(RbmiResults$RubinFinalVisitSummary, file = file.path(ApplicationRbmiDir, "BtheB_RbmiRubinFinalVisitSummary.csv"), row.names = FALSE)

DrawKeyRbmiCiLinePoint <- function(Data, Params, Size) {
  DataLine <- Data
  DataPoint <- Data
  DataPoint$fill <- Data$fill
  DataPoint$colour <- "black"
  
  grid::grobTree(
    ggplot2::draw_key_vpath(Data, Params, Size),
    ggplot2::draw_key_path(DataLine, Params, Size),
    ggplot2::draw_key_point(DataPoint, Params, Size)
  )
}

RuleOrder <- c("MAR", "WJ2R(0.50)", "J2R", "CR")

RuleOffset <- c(
  "MAR" = -0.24,
  "WJ2R(0.50)" = -0.08,
  "J2R" = 0.08,
  "CR" = 0.24
)

RuleColors <- c(
  "MAR" = "#2C7FB8",
  "WJ2R(0.50)" = "#1B9E77",
  "J2R" = "#D95F02",
  "CR" = "#C06CAB"
)

RuleShapes <- c(
  "MAR" = 21,
  "WJ2R(0.50)" = 24,
  "J2R" = 22,
  "CR" = 23
)

RbmiContrastPlotData <- RbmiResults$RubinContrastSummary %>%
  mutate(
    RuleLabel = factor(RuleLabel, levels = RuleOrder),
    VisitMonthPlot = VisitMonth + unname(RuleOffset[as.character(RuleLabel)])
  ) %>%
  arrange(RuleLabel, VisitMonth)

RbmiContrastPlot <- ggplot(
  RbmiContrastPlotData,
  aes(
    x = VisitMonthPlot,
    y = Estimate,
    group = RuleLabel,
    color = RuleLabel
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.7,
    color = "grey50"
  ) +
  geom_errorbar(
    aes(ymin = Lower, ymax = Upper),
    width = 0.06,
    linewidth = 0.85,
    alpha = 0.9,
    show.legend = FALSE
  ) +
  geom_line(
    linewidth = 1.05,
    alpha = 0.95,
    key_glyph = DrawKeyRbmiCiLinePoint
  ) +
  geom_point(
    aes(
      shape = RuleLabel,
      fill = RuleLabel
    ),
    size = 4.2,
    stroke = 0.9,
    color = "black",
    show.legend = FALSE
  ) +
  scale_x_continuous(
    breaks = VisitInfoModel$VisitMonth,
    labels = as.character(VisitInfoModel$VisitMonth),
    minor_breaks = NULL
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.03, 0.06))
  ) +
  scale_color_manual(
    name = "Rule",
    values = RuleColors,
    breaks = RuleOrder
  ) +
  scale_fill_manual(
    name = "Rule",
    values = RuleColors,
    breaks = RuleOrder
  ) +
  scale_shape_manual(
    name = "Rule",
    values = RuleShapes,
    breaks = RuleOrder
  ) +
  labs(
    x = "Month",
    y = "Treatment-arm difference in mean BDI-II"
  ) +
  guides(
    color = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        shape = unname(RuleShapes[RuleOrder]),
        fill = unname(RuleColors[RuleOrder]),
        colour = unname(RuleColors[RuleOrder]),
        linewidth = 1.05,
        size = 5.5,
        stroke = 0.9,
        alpha = 1
      )
    ),
    fill = "none",
    shape = "none"
  ) +
  theme_classic(base_size = 18) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 24),
    legend.text = element_text(size = 22),
    legend.key.height = grid::unit(3.3, "lines"),
    legend.key.width = grid::unit(2.5, "lines"),
    legend.spacing.x = grid::unit(1.0, "lines"),
    legend.box.spacing = grid::unit(0.4, "lines"),
    axis.title = element_text(size = 26),
    axis.text = element_text(size = 22),
    axis.line = element_line(linewidth = 0.75, color = "black"),
    panel.grid = element_blank(),
    plot.title = element_blank()
  )

ggsave(
  filename = file.path(ApplicationRbmiDir, "BtheB_RbmiContrastPlot.pdf"),
  plot = RbmiContrastPlot,
  width = 10.8,
  height = 8.7,
  device = cairo_pdf
)

print(RbmiResults$TriggerInfo$TriggerSummary)
print(RbmiResults$MiFinalVisitSummary)
print(RbmiResults$RubinFinalVisitSummary)

ModelComparisonDir <- file.path(getwd(), "BtheB_ModelComparison")
dir.create(ModelComparisonDir, recursive = TRUE, showWarnings = FALSE)

NamedLooComparison <- loo::loo_compare(list(
  MixedBoundary = MixedLoo,
  ContinuousBounded = ContinuousBoundedLoo,
  Gaussian = GaussianLoo
))

LooSummaryTable <- data.frame(
  Model = c("MixedBoundary", "ContinuousBounded", "Gaussian"),
  ElpdLoo = c(
    MixedLoo$estimates["elpd_loo", "Estimate"],
    ContinuousBoundedLoo$estimates["elpd_loo", "Estimate"],
    GaussianLoo$estimates["elpd_loo", "Estimate"]
  ),
  ElpdLooSe = c(
    MixedLoo$estimates["elpd_loo", "SE"],
    ContinuousBoundedLoo$estimates["elpd_loo", "SE"],
    GaussianLoo$estimates["elpd_loo", "SE"]
  ),
  PLoo = c(
    MixedLoo$estimates["p_loo", "Estimate"],
    ContinuousBoundedLoo$estimates["p_loo", "Estimate"],
    GaussianLoo$estimates["p_loo", "Estimate"]
  ),
  PLooSe = c(
    MixedLoo$estimates["p_loo", "SE"],
    ContinuousBoundedLoo$estimates["p_loo", "SE"],
    GaussianLoo$estimates["p_loo", "SE"]
  ),
  Looic = c(
    MixedLoo$estimates["looic", "Estimate"],
    ContinuousBoundedLoo$estimates["looic", "Estimate"],
    GaussianLoo$estimates["looic", "Estimate"]
  ),
  LooicSe = c(
    MixedLoo$estimates["looic", "SE"],
    ContinuousBoundedLoo$estimates["looic", "SE"],
    GaussianLoo$estimates["looic", "SE"]
  )
)

LooCompareTable <- data.frame(
  Model = rownames(NamedLooComparison),
  NamedLooComparison,
  row.names = NULL,
  check.names = FALSE
)

write.csv(
  LooSummaryTable,
  file = file.path(ModelComparisonDir, "BtheB_LooSummary.csv"),
  row.names = FALSE
)

write.csv(
  LooCompareTable,
  file = file.path(ModelComparisonDir, "BtheB_LooCompare.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(print(MixedLoo)),
  con = file.path(ModelComparisonDir, "BtheB_MixedBoundaryLoo.txt")
)

writeLines(
  capture.output(print(ContinuousBoundedLoo)),
  con = file.path(ModelComparisonDir, "BtheB_ContinuousBoundedLoo.txt")
)

writeLines(
  capture.output(print(GaussianLoo)),
  con = file.path(ModelComparisonDir, "BtheB_GaussianLoo.txt")
)

writeLines(
  capture.output(print(NamedLooComparison)),
  con = file.path(ModelComparisonDir, "BtheB_LooCompare.txt")
)

BestModel <- rownames(NamedLooComparison)[1]

writeLines(
  c(
    paste("Preferred model by loo_compare:", BestModel),
    "",
    "Model-specific estimates:",
    capture.output(print(LooSummaryTable)),
    "",
    "Pairwise loo_compare output:",
    capture.output(print(NamedLooComparison))
  ),
  con = file.path(ModelComparisonDir, "BtheB_LooBriefSummary.txt")
)