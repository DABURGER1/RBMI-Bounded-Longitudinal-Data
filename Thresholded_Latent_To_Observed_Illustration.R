library(ggplot2)
library(dplyr)
library(patchwork)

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

SimulateThresholdedOutcome <- function(NDraws, MuValue, SigmaValue, LowerBound, UpperBound, LowerThreshold, UpperThreshold, Seed = 123) {
  set.seed(Seed)
  
  HVec <- rnorm(NDraws, mean = MuValue, sd = SigmaValue)
  
  YVec <- vapply(
    HVec,
    FUN = MapLatentToObserved,
    FUN.VALUE = numeric(1),
    LowerBound = LowerBound,
    UpperBound = UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold
  )
  
  data.frame(
    HValue = HVec,
    YValue = YVec,
    AtLower = YVec == LowerBound,
    AtUpper = YVec == UpperBound,
    Interior = YVec > LowerBound & YVec < UpperBound
  )
}

MakeThresholdedIllustration <- function(
    MuValue,
    SigmaValue,
    LowerBound = 0,
    UpperBound = 63,
    ScoreStep = 1,
    NDraws = 200000,
    Seed = 123,
    ScenarioLabel = "Illustration"
) {
  LowerThreshold <- qnorm((ScoreStep / 2) / (UpperBound - LowerBound + ScoreStep))
  UpperThreshold <- qnorm((UpperBound - LowerBound + ScoreStep - ScoreStep / 2) / (UpperBound - LowerBound + ScoreStep))
  
  SimData <- SimulateThresholdedOutcome(
    NDraws = NDraws,
    MuValue = MuValue,
    SigmaValue = SigmaValue,
    LowerBound = LowerBound,
    UpperBound = UpperBound,
    LowerThreshold = LowerThreshold,
    UpperThreshold = UpperThreshold,
    Seed = Seed
  )
  
  LowerMass <- mean(SimData$AtLower)
  UpperMass <- mean(SimData$AtUpper)
  
  LatentGrid <- seq(MuValue - 4 * SigmaValue, MuValue + 4 * SigmaValue, length.out = 1000)
  LatentData <- data.frame(
    HValue = LatentGrid,
    Density = dnorm(LatentGrid, mean = MuValue, sd = SigmaValue)
  )
  
  InteriorData <- SimData %>%
    filter(Interior)
  
  BoundMassData <- data.frame(
    Bound = factor(c("Lower", "Upper"), levels = c("Lower", "Upper")),
    XValue = c(LowerBound, UpperBound),
    Mass = c(LowerMass, UpperMass)
  )
  
  LatentPlot <- ggplot(LatentData, aes(x = HValue, y = Density)) +
    geom_line(linewidth = 1.0) +
    geom_vline(
      xintercept = c(LowerThreshold, UpperThreshold),
      linetype = "dashed",
      linewidth = 0.8,
      color = "grey55"
    ) +
    annotate(
      "text",
      x = LowerThreshold + 0.12,
      y = max(LatentData$Density) * 0.95,
      label = "a[i]",
      parse = TRUE,
      vjust = -0.15,
      hjust = -0.1,
      size = 7
    ) +
    annotate(
      "text",
      x = UpperThreshold - 0.12,
      y = max(LatentData$Density) * 0.95,
      label = "b[i]",
      parse = TRUE,
      vjust = -0.15,
      hjust = 1.1,
      size = 7
    ) +
    labs(
      title = paste0(ScenarioLabel, ": latent scale"),
      x = expression(H[it]),
      y = "Density"
    ) +
    theme_classic(base_size = 22) +
    theme(
      plot.title = element_text(size = 22),
      axis.title = element_text(size = 22),
      axis.text = element_text(size = 22)
    )
  
  ObservedHistogramPlot <- ggplot() +
    geom_histogram(
      data = InteriorData,
      aes(x = YValue, y = after_stat(density)),
      bins = 80,
      boundary = LowerBound,
      fill = "#F3E55D",
      color = "grey75",
      linewidth = 0.15
    ) +
    geom_segment(
      data = BoundMassData,
      aes(x = XValue, xend = XValue, y = 0, yend = Mass),
      linewidth = 1.2,
      color = "#D62728"
    ) +
    annotate(
      "text",
      x = LowerBound + 0.6,
      y = LowerMass,
      label = paste0("Pr(Y[it]==L[i])==", sprintf("%.2f", LowerMass)),
      parse = TRUE,
      hjust = 0,
      vjust = -0.45,
      size = 7
    ) +
    annotate(
      "text",
      x = UpperBound - 2.0,
      y = max(UpperMass, 0.002),
      label = paste0("Pr(Y[it]==U[i])==", sprintf("%.2f", UpperMass)),
      parse = TRUE,
      hjust = 1,
      vjust = -0.45,
      size = 7
    ) +
    labs(
      title = paste0(ScenarioLabel, ": observed scale"),
      x = expression(Y[it]),
      y = "Density / point mass"
    ) +
    theme_classic(base_size = 22) +
    theme(
      plot.title = element_text(size = 22),
      axis.title = element_text(size = 22),
      axis.text = element_text(size = 22)
    )
  
  CdfData <- SimData %>%
    arrange(YValue) %>%
    mutate(Ecdf = seq_along(YValue) / n())
  
  ObservedCdfPlot <- ggplot(CdfData, aes(x = YValue, y = Ecdf)) +
    stat_ecdf(linewidth = 1.0) +
    labs(
      title = paste0(ScenarioLabel, ": observed-scale CDF"),
      x = expression(Y[it]),
      y = "CDF"
    ) +
    theme_classic(base_size = 22) +
    theme(
      plot.title = element_text(size = 22),
      axis.title = element_text(size = 22),
      axis.text = element_text(size = 22)
    )
  
  list(
    SimData = SimData,
    LatentPlot = LatentPlot,
    ObservedHistogramPlot = ObservedHistogramPlot,
    ObservedCdfPlot = ObservedCdfPlot,
    TwoPanelPlot = (LatentPlot + ObservedHistogramPlot) + plot_layout(nrow = 1, ncol = 2, widths = c(1, 1.15)),
    ThreePanelPlot = LatentPlot + ObservedHistogramPlot + ObservedCdfPlot + plot_layout(ncol = 1),
    LowerMass = LowerMass,
    UpperMass = UpperMass
  )
}

LowerBound <- 0
UpperBound <- 63
ScoreStep <- 1

IllustrationLow <- MakeThresholdedIllustration(
  MuValue = 0.0,
  SigmaValue = 1.1,
  LowerBound = LowerBound,
  UpperBound = UpperBound,
  ScoreStep = ScoreStep,
  NDraws = 1000000,
  Seed = 101,
  ScenarioLabel = "Low boundary mass"
)

IllustrationLower <- MakeThresholdedIllustration(
  MuValue = -1.1,
  SigmaValue = 1.0,
  LowerBound = LowerBound,
  UpperBound = UpperBound,
  ScoreStep = ScoreStep,
  NDraws = 1000000,
  Seed = 102,
  ScenarioLabel = "Lower-bound mass"
)

IllustrationUpper <- MakeThresholdedIllustration(
  MuValue = 1.1,
  SigmaValue = 1.0,
  LowerBound = LowerBound,
  UpperBound = UpperBound,
  ScoreStep = ScoreStep,
  NDraws = 1000000,
  Seed = 103,
  ScenarioLabel = "Upper-bound mass"
)

ObservedOnlyFigure <- (
  IllustrationLow$ObservedHistogramPlot +
    IllustrationLower$ObservedHistogramPlot +
    IllustrationUpper$ObservedHistogramPlot
) + plot_layout(ncol = 1)

ggsave(
  filename = "ThresholdedObservedIllustration.pdf",
  plot = ObservedOnlyFigure,
  width = 8,
  height = 15,
  device = cairo_pdf
)

ggsave(
  filename = "ThresholdedTwoPanel_LowerMass.pdf",
  plot = IllustrationLower$TwoPanelPlot,
  width = 14,
  height = 6,
  device = cairo_pdf
)

ggsave(
  filename = "ThresholdedThreePanel_LowerMass.pdf",
  plot = IllustrationLower$ThreePanelPlot,
  width = 8,
  height = 15,
  device = cairo_pdf
)