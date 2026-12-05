# ======================== Statistical Analysis ========================
# Adaptation of Jaimy's statsfigs.R
# Envelope and Word Onset
# Chunk-by-chunk and trial-by-trial analysis

library(dplyr)
library(tidyr)
library(rstatix)
library(ggplot2)

# ======================== 1. Configuration ========================

dataDir <- "/Users/manon/Documents/Uni/Trinity4/FYP/CNSP-resources/CNSP/myScripts/AnalysisScriptsR/data"

subjectType <- "superSubject" # or "individual"
woDir <- file.path(dataDir, subjectType, "wordOnset")

analysisType <- "chunk" # "chunk" or "trial"

nCommonEnv <- if (analysisType == "chunk") 12 else 8
nCommonWo <- 9

chunkLength <- 10
showAll <- FALSE

# Directory to save figures
figureDir <- file.path(dirname(dataDir), "figures", analysisType)
dir.create(figureDir, recursive = TRUE, showWarnings = FALSE)


# ======================== 2. Load Data ========================

readMeasurement <- function(folder, filename) {
  
  data <- read.csv(
    file.path(dataDir, folder, filename),
    na.strings = c("NaN", "NA", "")
  )
  
  names(data) <- sub("^position", analysisType, names(data))
  
  return(data)
}

# Envelope
if (analysisType == "chunk") {
  envN1 <- readMeasurement("envelope_chunks", "N1mean.csv")
  envP2 <- readMeasurement("envelope_chunks", "P2maximum.csv")
  envCorr <- readMeasurement("envelope_chunks", "prediction_corr.csv")
} else {
  envN1 <- readMeasurement("envelope", "N1maximum.csv")
  envP2 <- readMeasurement("envelope", "P2maximum.csv")
  envCorr <- readMeasurement("envelope", "prediction_corr.csv")
  
}

# Word onset
if (analysisType == "chunk") {
  folder <- file.path(subjectType, "wordOnset")

  woPeak <- readMeasurement(folder, "peakn400.csv")
  woMean <- readMeasurement(folder, "meann400.csv")
  woCorr <- readMeasurement(folder, "prediction_corr.csv")
}


# ======================== 3. Prepare Data ========================

prepareData <- function(data, nCommon = NULL,
                        analysisType = "chunk") {
  
  # First column contains dataset names
  names(data)[1] <- "dataset"
  
  # Find chunk or trial columns
  columns <- grep(
    paste0("^", analysisType, "[0-9]+$"),
    names(data), value = TRUE
  )
  
  # Order columns numerically
  columns <- columns[order(
    as.integer(sub(analysisType, "", columns))
  )]
  
  # Select common chunks/trials if requested
  if (!is.null(nCommon)) {
    columns <- paste0(analysisType, 1:nCommon)
  }
  
  if (length(columns) < 2 ||
      !all(columns %in% names(data))) {
    stop("Missing chunk or trial columns.")
  }
  
  data <- data[, c("dataset", columns)]
  
  # Remove datasets with no valid measurements
  values <- as.matrix(data[, columns])
  
  data <- data[rowSums(is.finite(values)) > 0, , drop = FALSE]
  
  if (nrow(data) < 2) {
    stop("Not enough datasets.")
  }
  
  # Common chunks must contain complete paired observations
  if (!is.null(nCommon) &&
      any(!is.finite(as.matrix(data[, columns])))) {
    stop("Missing measurements within common chunks/trials.")
  }
  
  if (anyDuplicated(data$dataset)) {
    stop("Dataset names must be unique.")
  }
  
  # Convert wide format to long format
  dataLong <- data %>%
    pivot_longer(
      cols = all_of(columns),
      names_to = "chunk",
      values_to = "value"
    )
  
  dataLong$chunk <- factor(
    dataLong$chunk,
    levels = columns
  )
  
  return(dataLong)
}


# ======================== 4. Friedman Test ========================

friedmanTest <- function(data, nCommon,
                         analysisType = "chunk") {
  
  dataLong <- prepareData(data, nCommon, analysisType)
  
  cat("Datasets included:",
      n_distinct(dataLong$dataset), "\n")
  
  result <- dataLong %>%
    friedman_test(value ~ chunk | dataset)
  
  return(result)
}


# ======================== 5. Pairwise Comparisons ========================

pairWiseComparaison <- function(data, nCommon,
                                mode = "first",
                                analysisType = "chunk") {
  
  dataLong <- prepareData(data, nCommon, analysisType)
  
  # Ensure observations are paired by dataset
  dataLong <- arrange(dataLong, chunk, dataset)
  
  chunks <- levels(dataLong$chunk)
  
  stopifnot(mode %in% c("first", "all"))
  
  if (mode == "first") {
    
    # Compare first chunk with every other chunk
    comparisons <- lapply(
      chunks[-1],
      function(x) c(chunks[1], x)
    )
    
  } else {
    
    # Compare every possible pair of chunks
    comparisons <- combn(chunks, 2, simplify = FALSE)
    
  }
  
  result <- dataLong %>%
    wilcox_test(
      value ~ chunk,
      paired = TRUE,
      comparisons = comparisons,
      p.adjust.method = "fdr"
    )
  
  return(result)
}


# ======================== 6. Plot Configuration ========================

# Jaimy's colour palette
datasetColours <- c(
  "#E31A1C",
  "green4",
  "#6A3D9A",
  "#FF7F00",
  "gold1",
  "maroon",
  "deeppink1",
  "blue1",
  "darkorange4",
  "green1",
  "yellow4",
  "gray70",
  "gray25"
)

# Assign a consistent colour to each dataset
series <- unique(c(
  as.character(envN1[[1]]),
  as.character(envP2[[1]]),
  as.character(envCorr[[1]])
))

if (analysisType == "chunk") {
  
  series <- unique(c(
    series,
    as.character(woPeak[[1]]),
    as.character(woMean[[1]]),
    as.character(woCorr[[1]])
  ))
  
}

# Add colours if more datasets are present
if (length(series) > length(datasetColours)) {
  
  datasetColours <- c(
    datasetColours,
    hcl.colors(
      length(series) - length(datasetColours),
      "Dark 3"
    )
  )
  
}

datasetColours <- setNames(
  datasetColours[seq_along(series)],
  series
)

# Figure appearance
plotTheme <- theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

# Convert chunk numbers to time intervals
positionLabels <- function(chunks, analysisType) {
  
  index <- as.integer(sub(analysisType, "", chunks))
  
  if (analysisType == "chunk") {
    
    return(paste0(
      (index - 1) * chunkLength,
      "-",
      index * chunkLength
    ))
    
  } else {
    
    return(as.character(index))
    
  }
}


# ======================== 7. Line Figure ========================

plotLineFigure <- function(data, title, nCommon,
                           colour, yLabel,
                           analysisType = "chunk") {
  
  dataLong <- prepareData(data, nCommon, analysisType)
  
  # Calculate mean and standard error for each chunk
  summaryData <- dataLong %>%
    group_by(chunk) %>%
    summarise(
      meanValue = mean(value),
      se = sd(value) / sqrt(n()),
      .groups = "drop"
    )
  
  summaryData$position <- seq_len(nrow(summaryData))
  
  # Plot mean +/- SEM
  plot <- ggplot(
    summaryData,
    aes(x = position, y = meanValue)
  ) +
    
    geom_ribbon(
      aes(
        ymin = meanValue - se,
        ymax = meanValue + se
      ),
      fill = colour,
      alpha = 0.2
    ) +
    
    geom_line(
      colour = colour,
      linewidth = 1.5
    ) +
    
    geom_point(
      colour = colour,
      size = 3
    ) +
    
    scale_x_continuous(
      breaks = summaryData$position,
      labels = positionLabels(
        summaryData$chunk, analysisType
      )
    ) +
    
    labs(
      title = title,
      x = if (analysisType == "chunk") "Time chunk (s)" else "Trial",
      y = yLabel
    ) +
    
    plotTheme
  
  return(plot)
}


# ======================== 8. Violin Figure ========================

plotViolinFigure <- function(data, title, colour,
                             yLabel, nCommon = NULL,
                             analysisType = "chunk",
                             pairwiseResults = NULL) {
  
  dataLong <- prepareData(data, nCommon, analysisType)
  
  # Remove missing values and empty chunks from the figure
  dataLong <- dataLong %>%
    filter(is.finite(value))
  
  plot <- ggplot(
    dataLong,
    aes(x = chunk, y = value)
  ) +
    
    # Distribution of measurements
    geom_violin(
      width = 1,
      linewidth = 0.85,
      alpha = 0.4,
      fill = colour,
      colour = colour
    ) +
    
    # Horizontal bar representing the mean
    stat_summary(
      fun = mean,
      geom = "crossbar",
      width = 0.85,
      colour = colour
    ) +
    
    # Individual dataset measurements
    geom_jitter(
      width = 0.2,
      size = 2,
      aes(colour = dataset),
    ) +
    
    scale_colour_manual(
      values = datasetColours
    ) +
    
    scale_x_discrete(
      labels = function(x) positionLabels(x, analysisType)
    ) +
    
    guides(
      colour = guide_legend(
        override.aes = list(size = 5)
      )
    ) +
    
    labs(
      title = title,
      x = if (analysisType == "chunk") "Time chunk (s)" else "Trial",
      y = yLabel,
      colour = "Data set"
    ) +
    
    plotTheme
  
  
  # Add statistical significance stars
  if (!is.null(pairwiseResults)) {
    
    # Keep only significant comparisons
    stars <- pairwiseResults %>%
      filter(p.adj <= 0.05)
    
    # Place stars slightly above the highest measurement
    yRange <- max(dataLong$value) - min(dataLong$value)
    
    stars$yPosition <- max(dataLong$value) + 0.05 * yRange
    
    # Add stars to the plot
    plot <- plot +
      geom_text(
        data = stars,
        aes(
          x = group2,
          y = yPosition,
          label = p.adj.signif
        ),
        inherit.aes = FALSE,
        size = 5
      )
  }
  
  return(plot)
}


# ======================== 9. Display and Save Figures ========================

saveFigures <- function(data, title, colour, yLabel,
                        nCommon, analysisType = "chunk",
                        showAll = FALSE, 
                        pairwiseResults = NULL) {
  
  name <- gsub(" ", "_", title, fixed = TRUE)
  
  # Line plot of common chunks
  linePlot <- plotLineFigure(
    data, title, nCommon, colour, yLabel, analysisType
  )
  
  print(linePlot)
  
  ggsave(
    file.path(figureDir, paste0(name, "_line.png")),
    linePlot,
    width = 15,
    height = 6.5,
    dpi = 150
  )
  
  # Violin plot of common chunks
  violinCommon <- plotViolinFigure(
    data, title, colour, yLabel,
    nCommon, analysisType,
    pairwiseResults = pairwiseResults
  )
  
  print(violinCommon)
  
  ggsave(
    file.path(figureDir, paste0(name, "_violin_common.png")),
    violinCommon,
    width = 15,
    height = 6.5,
    dpi = 150
  )
  
  # Optional violin plot of all available chunks
  if (showAll) {
    
    violinAll <- plotViolinFigure(
      data, title, colour, yLabel,
      analysisType = analysisType,
      pairwiseResults = pairwiseResults
    )
    
    print(violinAll)
    
    ggsave(
      file.path(figureDir, paste0(name, "_violin_all.png")),
      violinAll,
      width = 15,
      height = 6.5,
      dpi = 150
    )
    
  }
}


# ======================== 10. Envelope ========================

# ------------------------ P2 ------------------------

pFriedmanP2 <- friedmanTest(
  envP2, nCommonEnv, analysisType
)

print(pFriedmanP2)

pwcP2 <- NULL

if (pFriedmanP2$p[1] < 0.05) {
  
  pwcP2 <- pairWiseComparaison(
    envP2, nCommonEnv, "first", analysisType
  )
  
  print(pwcP2)
}

saveFigures(
  envP2,
  "Envelope P2",
  "#619CFF",
  "Normalised P2 GFP maximum",
  nCommonEnv,
  analysisType,
  showAll,
  pairwiseResults = pwcP2
)


# ------------------------ N1 ------------------------

pFriedmanN1 <- friedmanTest(
  envN1, nCommonEnv, analysisType
)

print(pFriedmanN1)
pwcN1 <- NULL
if (pFriedmanN1$p[1] < 0.05) {
  
  pwcN1 <- pairWiseComparaison(
    envN1, nCommonEnv, "first", analysisType
  )
  print(pwcN1)
}

saveFigures(
  envN1,
  "Envelope N1",
  "#F8766D",
  "Normalised N1 GFP",
  nCommonEnv,
  analysisType,
  showAll,
  pairwiseResults = pwcN1
)


# ------------------------ Correlation ------------------------

pFriedmanEnvCorr <- friedmanTest(
  envCorr, nCommonEnv, analysisType
)

print(pFriedmanEnvCorr)

pwcCorr <- NULL
if (pFriedmanEnvCorr$p[1] < 0.05) {
  
  pwcCorr <- pairWiseComparaison(
    envCorr, nCommonEnv, "first", analysisType
  )
  print(pwcCorr)
  
}

saveFigures(
  envCorr,
  "Envelope Correlation",
  "#00BA38",
  "Raw prediction correlation (r)",
  nCommonEnv,
  analysisType,
  showAll,
  pairwiseResults = pwcCorr
)


# ======================== 11. Word Onset ========================

if (analysisType == "chunk") {
  
  # ------------------------ N400 Peak ------------------------
  
  pFriedmanWoPeak <- friedmanTest(
    woPeak, nCommonWo, analysisType
  )
  
  print(pFriedmanWoPeak)
  
  pwcWoPeak <- NULL
  if (pFriedmanWoPeak$p[1] < 0.05) {
    
    pwcWoPeak <- pairWiseComparaison(
      woPeak, nCommonWo, "all", analysisType
    )
    print(pwcWoPeak)
  }
  
  saveFigures(
    woPeak,
    "Word Onset N400 Peak",
    "#619CFF",
    "Normalised N400-chunk minimum",
    nCommonWo,
    analysisType,
    showAll,
    pairwiseResults = pwcWoPeak
  )
  
  
  # ------------------------ N400 Mean ------------------------
  
  pFriedmanWoMean <- friedmanTest(
    woMean, nCommonWo, analysisType
  )
  
  print(pFriedmanWoMean)
  pwcWoMean <- NULL
  if (pFriedmanWoMean$p[1] < 0.05) {
    
    pwcWoMean <- pairWiseComparaison(
      woMean, nCommonWo, "all", analysisType
    )
    print(pwcWoMean)
    
  }
  
  saveFigures(
    woMean,
    "Word Onset N400 Mean",
    "#F8766D",
    "Normalised N400-chunk mean",
    nCommonWo,
    analysisType,
    showAll,
    pairwiseResults = pwcWoMean
  )
  
  
  # ------------------------ Correlation ------------------------
  
  pFriedmanWoCorr <- friedmanTest(
    woCorr, nCommonWo, analysisType
  )
  
  print(pFriedmanWoCorr)
  pwcWoCorr <- NULL
  if (pFriedmanWoCorr$p[1] < 0.05) {
    
    pwcWoCorr <- pairWiseComparaison(
      woCorr, nCommonWo, "all", analysisType
    )
    print(pwcWoCorr)
  }
  
  saveFigures(
    woCorr,
    "Word Onset Correlation",
    "#00BA38",
    "Raw prediction correlation (r)",
    nCommonWo,
    analysisType,
    showAll,
    pairwiseResults = pwcWoCorr
  )
  
}

cat("Figures saved to:", figureDir, "\n")