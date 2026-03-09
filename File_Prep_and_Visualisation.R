#COMBINED FILE PREPARATION
# Load required library
library(readxl)
library(writexl)
library(dplyr)

# Read the normalized file (main file)
normalized <- read_excel("normalized.xlsx")

# List of stats files with their comparison names
stats_files <- c(
  "d0-d1_stats.xlsx",
  "d28-d29_stats.xlsx",
  "d56-d57_stats.xlsx",
  "d0-d28_stats.xlsx",
  "d0-d56_stats.xlsx",
  "d0-d84_stats.xlsx"
)

# Extract comparison names (e.g., "d0-d1" from "d0-d1_stats.xlsx")
comparison_names <- gsub("_stats.xlsx", "", stats_files)

# Start with the normalized data
result <- normalized

# Loop through each stats file and join
for (i in seq_along(stats_files)) {
  # Read the stats file
  stats_data <- read_excel(stats_files[i])
  
  # Get the comparison name for suffixing
  comp_name <- comparison_names[i]
  
  # Rename columns (except hgnc_symbol)
  colnames(stats_data) <- ifelse(
    colnames(stats_data) == "hgnc_symbol",
    "hgnc_symbol",
    paste0(colnames(stats_data), "_", comp_name)
  )
  
  # Left join to keep only genes in normalized file
  result <- left_join(result, stats_data, by = "hgnc_symbol")
}

# Read TF list
tf_list <- read_excel("TF_list.xlsx")

# Create Transcription_Factor? column
result$`Transcription_Factor?` <- ifelse(
  result$hgnc_symbol %in% tf_list$hgnc_symbol,
  "Yes",
  "No"
)

# Write the result to a new Excel file
write_xlsx(result, "normalized_combined.xlsx")

# Print summary
cat("Combined file created successfully!\n")
cat("Total genes:", nrow(result), "\n")
cat("Total columns:", ncol(result), "\n")
cat("Transcription factors found:", sum(result$`Transcription_Factor?` == "Yes"), "\n")







#DIFFERENTIAL GENE EXPRESSION VISUALIZATION
# Load required libraries
library(readxl)
library(ggplot2)
library(limma)
library(ggrepel)
library(cowplot)
library(svglite)

# ============================================
# VECTOR OUTPUT TOGGLE
# If you get a systemfonts/svglite crash on SVG saves, set USE_SVG <- FALSE
# This switches all vector output to cairo_pdf (equally publication-ready).
# cairo_pdf is built into R — no extra package needed.
# To get SVGs back: update svglite and systemfonts, then set USE_SVG <- TRUE.
#   install.packages(c("systemfonts", "svglite"))
# ============================================

USE_SVG <- TRUE

save_vec <- function(path_no_ext, plot_obj, w, h) {
  ggsave(paste0(path_no_ext, ".png"), plot_obj, width = w, height = h, dpi = 300)
  if (isTRUE(USE_SVG)) {
    ggsave(paste0(path_no_ext, ".svg"), plot_obj, width = w, height = h)
  } else {
    ggsave(paste0(path_no_ext, ".pdf"), plot_obj, width = w, height = h, device = cairo_pdf)
  }
}

# Read the combined data
data <- read_excel("normalized_combined.xlsx")

# Define comparisons
comparisons <- c("d0-d1", "d28-d29", "d56-d57", "d0-d28", "d0-d56", "d0-d84")
short_term  <- c("d0-d1", "d28-d29", "d56-d57")
long_term   <- c("d0-d28", "d0-d56", "d0-d84")

# Extract expression matrix
expr_cols   <- grep("^d[0-9]+_Ind", names(data), value = TRUE)
expr_matrix <- as.matrix(data[, expr_cols])
rownames(expr_matrix) <- data$hgnc_symbol

# Create output directories
dir.create("DGE_plots_all_genes",    showWarnings = FALSE)
dir.create("DGE_plots_target_genes", showWarnings = FALSE)

day_colors <- c(
  'd0'  = "#779ecb",
  'd1'  = "#003399",
  'd28' = "#388E3C",
  'd29' = "#1B5E20",
  'd56' = "#F9A825",
  'd57' = "#E65100",
  'd84' = "#800000"
)

gender_map <- c(
  "Ind01"="F","Ind02"="F","Ind03"="F","Ind04"="F","Ind05"="F",
  "Ind07"="F","Ind08"="F","Ind09"="F","Ind10"="F","Ind11"="F",
  "Ind12"="F","Ind13"="F","Ind14"="F","Ind16"="F","Ind17"="F",
  "Ind18"="F","Ind19"="F","Ind20"="F","Ind21"="F","Ind23"="F",
  "Ind24"="M","Ind25"="M","Ind26"="M","Ind27"="M","Ind28"="M",
  "Ind29"="M","Ind30"="M","Ind31"="M","Ind32"="M","Ind34"="M",
  "Ind35"="M","Ind36"="M","Ind37"="M","Ind38"="M","Ind39"="M",
  "Ind40"="M","Ind41"="M","Ind42"="M","Ind43"="M","Ind44"="M",
  "Ind45"="M"
)


# GENES TO LABEL 
genes_to_label <- c("JUNB","ETS2","FOS","NR4A2","KLF10","CSRNP1","HIF1A")


# SHARED THEME
# ALL text elements explicitly bold 

bold_theme <- function() {
  theme_classic(base_size = 18) %+replace%
    theme(
      text             = element_text(family = "Helvetica", size = 18, face = "bold", color = "black"),
      axis.text        = element_text(size = 18, face = "bold", color = "black"),
      axis.text.x      = element_text(size = 18, face = "bold", color = "black"),
      axis.text.y      = element_text(size = 18, face = "bold", color = "black"),
      axis.title       = element_text(size = 18, face = "bold", color = "black"),
      axis.title.x     = element_text(size = 18, face = "bold", color = "black"),
      axis.title.y     = element_text(size = 18, face = "bold", color = "black"),
      legend.title     = element_text(size = 18, face = "bold", color = "black"),
      legend.text      = element_text(size = 16, face = "bold", color = "black"),
      plot.title       = element_text(size = 18, face = "bold", color = "black", hjust = 0.5),
      plot.caption     = element_text(size = 14, face = "bold", color = "black", hjust = 0.5),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border     = element_blank(),
      axis.line        = element_line(color = "black", linewidth = 1),
      axis.ticks       = element_line(color = "black", linewidth = 1),
      legend.position  = "right"
    )
}


# HELPER: Format comparison title

format_comparison_title <- function(comparison) {
  days <- strsplit(comparison, "-")[[1]]
  paste0(days[2], " Vs ", days[1])
}


# HELPER: Get target genes

get_target_genes <- function(data, comparison) {
  target_col <- paste0("Target_", comparison)
  fdr_col    <- paste0("FDR_",    comparison)
  pval_col   <- paste0("PValue_", comparison)
  
  if (target_col %in% names(data)) {
    tg <- data$hgnc_symbol[!is.na(data[[target_col]]) & data[[target_col]] == "Yes"]
    if (length(tg) > 0) return(list(genes = tg, criterion = "Target"))
  }
  if (fdr_col %in% names(data)) {
    tg <- data$hgnc_symbol[!is.na(data[[fdr_col]]) & data[[fdr_col]] < 0.05]
    if (length(tg) > 0) return(list(genes = tg, criterion = "FDR < 0.05"))
  }
  if (pval_col %in% names(data)) {
    tg <- data$hgnc_symbol[!is.na(data[[pval_col]]) & data[[pval_col]] < 0.05]
    if (length(tg) > 0) return(list(genes = tg, criterion = "Pval < 0.05"))
  }
  return(list(genes = NULL, criterion = "None"))
}


# HELPER: Calculate axis limits

calculate_axis_limits <- function(plots_list, axis = "x") {
  all_limits <- lapply(plots_list, function(p) {
    if (is.null(p)) return(NULL)
    ld <- suppressWarnings(ggplot_build(p))
    if (axis == "x") range(ld$data[[1]]$x, na.rm = TRUE)
    else             range(ld$data[[1]]$y, na.rm = TRUE)
  })
  all_limits <- all_limits[!sapply(all_limits, is.null)]
  if (length(all_limits) == 0) return(NULL)
  all_min <- min(sapply(all_limits, `[`, 1))
  all_max <- max(sapply(all_limits, `[`, 2))
  pad <- (all_max - all_min) * 0.05
  c(all_min - pad, all_max + pad)
}

# ============================================
# HELPER: Make combined 2x3 grid with ONE shared x-label and ONE shared y-label
# MODIFIED: legend.position="none" strips per-panel legends
# ============================================
make_combined_with_shared_axes <- function(plot_list, comps,
                                           x_label, y_label,
                                           ncol = 3, nrow = 2) {
  stripped <- lapply(plot_list[comps], function(p) {
    p + theme(axis.title.x    = element_blank(),
              axis.title.y    = element_blank(),
              legend.position = "none")
  })
  inner_grid   <- plot_grid(plotlist = stripped, ncol = ncol, nrow = nrow)
  y_label_plot <- ggdraw() + draw_label(y_label, fontface = "bold", size = 18, angle = 90)
  x_label_plot <- ggdraw() + draw_label(x_label, fontface = "bold", size = 18)
  with_y  <- plot_grid(y_label_plot, inner_grid, ncol = 2, rel_widths  = c(0.04, 1))
  with_xy <- plot_grid(with_y, x_label_plot,     nrow = 2, rel_heights = c(1, 0.04))
  return(with_xy)
}


# 1. MDS PLOT (ALL GENES)

create_mds_plot_all <- function(expr_matrix, gender_map, comparison, day_colors,
                                xlim = NULL, ylim = NULL) {
  days <- strsplit(comparison, "-")[[1]]
  day1 <- days[1]; day2 <- days[2]
  
  day_cols    <- grep(paste0("^(", day1, "|", day2, ")_Ind"), colnames(expr_matrix), value = TRUE)
  expr_subset <- expr_matrix[, day_cols]
  mds         <- plotMDS(expr_subset, plot = FALSE, top = 500)
  
  samples    <- colnames(expr_subset)
  day        <- gsub("_.*", "", samples)
  individual <- gsub(".*_",  "", samples)
  sex        <- gender_map[individual]
  
  mds_data <- data.frame(
    Dim1       = mds$x,
    Dim2       = mds$y,
    Day        = factor(day, levels = c(day1, day2)),
    Individual = individual,
    Sex        = factor(sex),
    Label      = samples
  )
  
  color_map <- day_colors[c(day1, day2)]
  n_genes   <- nrow(expr_subset)
  
  p <- ggplot(mds_data, aes(x = Dim1, y = Dim2, color = Day, shape = Sex, fill = Day)) +
    stat_ellipse(aes(group = Day, fill = Day),
                 geom = "polygon", level = 0.95, alpha = 0.2,
                 color = NA, show.legend = FALSE) +
    stat_ellipse(aes(group = Day, color = Day),
                 level = 0.95, linetype = 1, linewidth = 1.2,
                 show.legend = FALSE) +
    geom_point(size = 3, alpha = 1) +
    geom_text_repel(aes(label = Individual),
                    size = 5, fontface = "bold",
                    max.overlaps = 50, show.legend = FALSE) +
    scale_color_manual(values = color_map) +
    scale_fill_manual(values  = color_map) +
    scale_shape_manual(values = c("F" = 16, "M" = 17)) +
    labs(
      x     = "Leading logFC dim 1",
      y     = "Leading logFC dim 2",
      title = paste0("MDS Plot (n=", n_genes, " genes): ", format_comparison_title(comparison))
    ) +
    bold_theme()
  
  if (!is.null(xlim)) p <- p + xlim(xlim)
  if (!is.null(ylim)) p <- p + ylim(ylim)
  p
}


# 2. MDS PLOT (TARGET GENES)

create_mds_plot_target <- function(expr_matrix, gender_map, comparison, day_colors, target_info,
                                   xlim = NULL, ylim = NULL) {
  days <- strsplit(comparison, "-")[[1]]
  day1 <- days[1]; day2 <- days[2]
  
  target_genes <- target_info$genes
  criterion    <- target_info$criterion
  
  if (is.null(target_genes) || length(target_genes) == 0) return(NULL)
  
  day_cols             <- grep(paste0("^(", day1, "|", day2, ")_Ind"), colnames(expr_matrix), value = TRUE)
  target_genes_present <- target_genes[target_genes %in% rownames(expr_matrix)]
  if (length(target_genes_present) == 0) return(NULL)
  
  expr_subset <- expr_matrix[target_genes_present, day_cols]
  mds         <- plotMDS(expr_subset, plot = FALSE, top = min(500, nrow(expr_subset)))
  
  samples    <- colnames(expr_subset)
  day        <- gsub("_.*", "", samples)
  individual <- gsub(".*_",  "", samples)
  sex        <- gender_map[individual]
  
  mds_data <- data.frame(
    Dim1       = mds$x,
    Dim2       = mds$y,
    Day        = factor(day, levels = c(day1, day2)),
    Individual = individual,
    Sex        = factor(sex),
    Label      = samples
  )
  
  color_map <- day_colors[c(day1, day2)]
  
  p <- ggplot(mds_data, aes(x = Dim1, y = Dim2, color = Day, shape = Sex, fill = Day)) +
    stat_ellipse(aes(group = Day, fill = Day),
                 geom = "polygon", level = 0.95, alpha = 0.2,
                 color = NA, show.legend = FALSE) +
    stat_ellipse(aes(group = Day, color = Day),
                 level = 0.95, linetype = 1, linewidth = 1.2,
                 show.legend = FALSE) +
    geom_point(size = 3, alpha = 1) +
    geom_text_repel(aes(label = Individual),
                    size = 5, fontface = "bold",
                    max.overlaps = 50, show.legend = FALSE) +
    scale_color_manual(values = color_map) +
    scale_fill_manual(values  = color_map) +
    scale_shape_manual(values = c("F" = 16, "M" = 17)) +
    labs(
      x     = "Leading logFC dim 1",
      y     = "Leading logFC dim 2",
      title = paste0("MDS Plot (", criterion, " genes, n=", length(target_genes_present), "): ",
                     format_comparison_title(comparison))
    ) +
    bold_theme()
  
  if (!is.null(xlim)) p <- p + xlim(xlim)
  if (!is.null(ylim)) p <- p + ylim(ylim)
  p
}


# 3. VOLCANO PLOT 

create_volcano_plot <- function(data, comparison, target_info, xlim = NULL, ylim = NULL) {
  logFC_col <- paste0("logFC_",  comparison)
  pval_col  <- paste0("PValue_", comparison)
  fdr_col   <- paste0("FDR_",    comparison)
  
  plot_data <- data.frame(
    Gene   = data$hgnc_symbol,
    logFC  = data[[logFC_col]],
    PValue = data[[pval_col]],
    FDR    = data[[fdr_col]]
  )
  plot_data         <- plot_data[complete.cases(plot_data), ]
  plot_data$NegLogP <- -log10(plot_data$PValue)
  
  has_fdr_sig <- any(plot_data$FDR < 0.05, na.rm = TRUE)
  
  if (has_fdr_sig) {
    plot_data$Significance <- "Not Significant"
    plot_data$Significance[plot_data$PValue < 0.05 & abs(plot_data$logFC) <= 0.25] <- "Pval < 0.05"
    plot_data$Significance[plot_data$PValue < 0.05 & abs(plot_data$logFC) >  0.25] <- "Pval < 0.05 & |Log2FC| > 0.25"
    plot_data$Significance[plot_data$FDR   < 0.05 & abs(plot_data$logFC) <= 0.25] <- "FDR < 0.05"
    plot_data$Significance[plot_data$FDR   < 0.05 & abs(plot_data$logFC) >  0.25] <- "FDR < 0.05 & |Log2FC| > 0.25"
    all_categories <- c("Not Significant","Pval < 0.05","Pval < 0.05 & |Log2FC| > 0.25",
                        "FDR < 0.05","FDR < 0.05 & |Log2FC| > 0.25")
    colors <- c(
      "Not Significant"               = "grey80",
      "Pval < 0.05"                   = "black",
      "Pval < 0.05 & |Log2FC| > 0.25" = "darkgreen",
      "FDR < 0.05"                    = "orange",
      "FDR < 0.05 & |Log2FC| > 0.25"  = "red"
    )
  } else {
    plot_data$Significance <- "Not Significant"
    plot_data$Significance[plot_data$PValue < 0.05 & abs(plot_data$logFC) <= 0.25] <- "Pval < 0.05"
    plot_data$Significance[plot_data$PValue < 0.05 & abs(plot_data$logFC) >  0.25] <- "Pval < 0.05 & |Log2FC| > 0.25"
    all_categories <- c("Not Significant","Pval < 0.05","Pval < 0.05 & |Log2FC| > 0.25")
    colors <- c(
      "Not Significant"               = "grey80",
      "Pval < 0.05"                   = "orange",
      "Pval < 0.05 & |Log2FC| > 0.25" = "red"
    )
  }
  
  counts <- table(plot_data$Significance)
  for (cat in all_categories) if (!(cat %in% names(counts))) counts[cat] <- 0
  
  label_genes     <- plot_data[plot_data$Gene %in% genes_to_label, ]
  n_pval_sig      <- sum(plot_data$PValue < 0.05, na.rm = TRUE)
  category_labels <- sapply(all_categories, function(cat) paste0(cat, " (n=", counts[cat], ")"))
  
  p <- ggplot(plot_data, aes(x = logFC, y = NegLogP, color = Significance)) +
    geom_point(alpha = 0.6, size = 2) +
    scale_color_manual(values = colors, breaks = all_categories, labels = category_labels) +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey30", linewidth = 0.8) +
    geom_hline(yintercept = -log10(0.05),   linetype = "dashed", color = "grey30", linewidth = 0.8) +
    labs(
      title   = format_comparison_title(comparison),
      x       = expression(Log[2]~fold~change),
      y       = expression(-Log[10]~P-value),
      caption = paste("Total (Pval < 0.05) =", n_pval_sig, "variables"),
      color   = "Significance"
    ) +
    bold_theme()
  
  if (!is.null(xlim)) p <- p + xlim(xlim)
  if (!is.null(ylim)) p <- p + ylim(ylim)
  
  if (nrow(label_genes) > 0) {
    p <- p + geom_text_repel(
      data          = label_genes,
      aes(label     = Gene),
      color         = "black",
      size          = 5,
      fontface      = "bold.italic",
      box.padding   = 0.5,
      max.overlaps  = 15,
      segment.color = "black",
      segment.size  = 0.5,
      show.legend   = FALSE
    )
  }
  p
}


# 4. MA PLOT 
# grey drawn first (back), most significant on top

create_ma_plot <- function(data, comparison, target_info, xlim = NULL, ylim = NULL) {
  logFC_col  <- paste0("logFC_",  comparison)
  logCPM_col <- paste0("logCPM_", comparison)
  pval_col   <- paste0("PValue_", comparison)
  fdr_col    <- paste0("FDR_",    comparison)
  
  plot_data <- data.frame(
    Gene   = data$hgnc_symbol,
    logFC  = data[[logFC_col]],
    logCPM = data[[logCPM_col]],
    PValue = data[[pval_col]],
    FDR    = data[[fdr_col]]
  )
  plot_data <- plot_data[complete.cases(plot_data), ]
  
  has_fdr_sig <- any(plot_data$FDR < 0.05, na.rm = TRUE)
  
  if (has_fdr_sig) {
    plot_data$Significance <- "Not Significant"
    plot_data$Significance[plot_data$PValue < 0.05 & abs(plot_data$logFC) <= 0.25] <- "Pval < 0.05"
    plot_data$Significance[plot_data$PValue < 0.05 & abs(plot_data$logFC) >  0.25] <- "Pval < 0.05 & |Log2FC| > 0.25"
    plot_data$Significance[plot_data$FDR   < 0.05 & abs(plot_data$logFC) <= 0.25] <- "FDR < 0.05"
    plot_data$Significance[plot_data$FDR   < 0.05 & abs(plot_data$logFC) >  0.25] <- "FDR < 0.05 & |Log2FC| > 0.25"
    all_categories     <- c("Not Significant","Pval < 0.05","Pval < 0.05 & |Log2FC| > 0.25",
                            "FDR < 0.05","FDR < 0.05 & |Log2FC| > 0.25")
    display_categories <- c("Not Significant","Pval < 0.05","Pval < 0.05 & |Log2FC| > 0.25",
                            "FDR < 0.05 & |Log2FC| > 0.25")
    colors <- c(
      "Not Significant"               = "grey80",
      "Pval < 0.05"                   = "black",
      "Pval < 0.05 & |Log2FC| > 0.25" = "darkgreen",
      "FDR < 0.05"                    = "orange",
      "FDR < 0.05 & |Log2FC| > 0.25"  = "red"
    )
    sig_order <- c("Not Significant","Pval < 0.05","Pval < 0.05 & |Log2FC| > 0.25",
                   "FDR < 0.05","FDR < 0.05 & |Log2FC| > 0.25")
  } else {
    plot_data$Significance <- "Not Significant"
    plot_data$Significance[plot_data$PValue < 0.05 & abs(plot_data$logFC) <= 0.25] <- "Pval < 0.05"
    plot_data$Significance[plot_data$PValue < 0.05 & abs(plot_data$logFC) >  0.25] <- "Pval < 0.05 & |Log2FC| > 0.25"
    all_categories     <- c("Not Significant","Pval < 0.05","Pval < 0.05 & |Log2FC| > 0.25")
    display_categories <- c("Not Significant","Pval < 0.05","Pval < 0.05 & |Log2FC| > 0.25")
    colors <- c(
      "Not Significant"               = "grey80",
      "Pval < 0.05"                   = "black",
      "Pval < 0.05 & |Log2FC| > 0.25" = "red"
    )
    sig_order <- c("Not Significant","Pval < 0.05","Pval < 0.05 & |Log2FC| > 0.25")
  }
  
  plot_data$Significance <- factor(plot_data$Significance, levels = sig_order)
  plot_data              <- plot_data[order(plot_data$Significance), ]
  
  counts <- table(plot_data$Significance)
  for (cat in all_categories) if (!(cat %in% names(counts))) counts[cat] <- 0
  
  label_genes <- plot_data[plot_data$Gene %in% genes_to_label, ]
  
  category_labels <- sapply(display_categories, function(cat) {
    count <- ifelse(cat %in% names(counts), counts[cat], 0)
    if (grepl("FDR", cat) && grepl("Log2FC", cat)) {
      paste0("FDR<0.05 & |logFC|>0.25\n(n=", count, ")")
    } else if (grepl("FDR", cat)) {
      paste0("FDR<0.05\n(n=", count, ")")
    } else if (grepl("Pval", cat) && grepl("Log2FC", cat)) {
      paste0("Pval<0.05 & |logFC|>0.25\n(n=", count, ")")
    } else if (grepl("Pval", cat)) {
      paste0("Pval < 0.05\n(n=", count, ")")
    } else {
      paste0("Not Significant\n(n=", count, ")")
    }
  })
  names(category_labels) <- display_categories
  
  p <- ggplot(plot_data, aes(x = logCPM, y = logFC, color = Significance)) +
    geom_point(alpha = 0.6, size = 2) +
    scale_color_manual(values = colors, breaks = display_categories, labels = category_labels) +
    geom_hline(yintercept = 0,             linetype = "solid",  color = "black",  linewidth = 1) +
    geom_hline(yintercept = c(-0.25, 0.25),linetype = "dashed", color = "grey30", linewidth = 0.8) +
    labs(
      title = format_comparison_title(comparison),
      x     = expression(Log[2]~Counts~Per~Million~(LogCPM)),
      y     = expression(Log[2]~Fold~Change~(LogFC))
    ) +
    bold_theme() +
    theme(legend.title = element_blank())
  
  if (!is.null(xlim)) p <- p + xlim(xlim)
  if (!is.null(ylim)) p <- p + ylim(ylim)
  
  if (nrow(label_genes) > 0) {
    p <- p + geom_text_repel(
      data          = label_genes,
      aes(label     = Gene),
      color         = "black",
      size          = 5,
      fontface      = "bold.italic",
      box.padding   = 0.5,
      max.overlaps  = 15,
      segment.color = "black",
      segment.size  = 0.5,
      show.legend   = FALSE
    )
  }
  p
}


# 5. GENERATE ALL INDIVIDUAL PLOTS (unscaled first)

cat(rep("=", 60), "\n", sep = "")
cat("Starting comprehensive plot generation...\n")
cat(rep("=", 60), "\n\n", sep = "")
cat("STEP 1: Creating individual plots (unscaled)\n")
cat(rep("-", 60), "\n", sep = "")

mds_plots_all    <- list()
mds_plots_target <- list()
volcano_plots    <- list()
ma_plots         <- list()

for (comp in comparisons) {
  cat(paste("  - Creating plots for", comp, "...\n"))
  target_info <- get_target_genes(data, comp)
  mds_plots_all[[comp]]  <- create_mds_plot_all(expr_matrix, gender_map, comp, day_colors)
  mds_plot               <- create_mds_plot_target(expr_matrix, gender_map, comp, day_colors, target_info)
  if (!is.null(mds_plot)) mds_plots_target[[comp]] <- mds_plot
  volcano_plots[[comp]]  <- create_volcano_plot(data, comp, target_info)
  ma_plots[[comp]]       <- create_ma_plot(data, comp, target_info)
}
cat("\n")

# 6. CALCULATE SCALING

cat("STEP 2: Calculating axis limits\n")
cat(rep("-", 60), "\n", sep = "")

mds_all_short_xlim    <- calculate_axis_limits(mds_plots_all[short_term], "x")
mds_all_short_ylim    <- calculate_axis_limits(mds_plots_all[short_term], "y")
mds_all_long_xlim     <- calculate_axis_limits(mds_plots_all[long_term],  "x")
mds_all_long_ylim     <- calculate_axis_limits(mds_plots_all[long_term],  "y")
mds_target_short_xlim <- calculate_axis_limits(mds_plots_target[short_term], "x")
mds_target_short_ylim <- calculate_axis_limits(mds_plots_target[short_term], "y")
mds_target_long_xlim  <- calculate_axis_limits(mds_plots_target[long_term],  "x")
mds_target_long_ylim  <- calculate_axis_limits(mds_plots_target[long_term],  "y")
volcano_short_xlim    <- calculate_axis_limits(volcano_plots[short_term], "x")
volcano_short_ylim    <- calculate_axis_limits(volcano_plots[short_term], "y")
volcano_long_xlim     <- calculate_axis_limits(volcano_plots[long_term],  "x")
volcano_long_ylim     <- calculate_axis_limits(volcano_plots[long_term],  "y")
ma_short_xlim         <- calculate_axis_limits(ma_plots[short_term], "x")
ma_short_ylim         <- calculate_axis_limits(ma_plots[short_term], "y")
ma_long_xlim          <- calculate_axis_limits(ma_plots[long_term],  "x")
ma_long_ylim          <- calculate_axis_limits(ma_plots[long_term],  "y")

cat("\n")

# 7. RECREATE WITH SCALING + SAVE INDIVIDUAL PLOTS

cat("STEP 3: Recreating scaled plots and saving\n")
cat(rep("-", 60), "\n", sep = "")

for (comp in comparisons) {
  cat(paste("  - Recreating scaled plots for", comp, "...\n"))
  target_info  <- get_target_genes(data, comp)
  is_short     <- comp %in% short_term
  
  mds_all_xlim    <- if (is_short) mds_all_short_xlim    else mds_all_long_xlim
  mds_all_ylim    <- if (is_short) mds_all_short_ylim    else mds_all_long_ylim
  mds_target_xlim <- if (is_short) mds_target_short_xlim else mds_target_long_xlim
  mds_target_ylim <- if (is_short) mds_target_short_ylim else mds_target_long_ylim
  volcano_xlim    <- if (is_short) volcano_short_xlim    else volcano_long_xlim
  volcano_ylim    <- if (is_short) volcano_short_ylim    else volcano_long_ylim
  ma_xlim         <- if (is_short) ma_short_xlim         else ma_long_xlim
  ma_ylim         <- if (is_short) ma_short_ylim         else ma_long_ylim
  
  # MDS all genes
  mds_plots_all[[comp]] <- create_mds_plot_all(
    expr_matrix, gender_map, comp, day_colors, mds_all_xlim, mds_all_ylim)
  save_vec(paste0("DGE_plots_all_genes/MDS_", comp),
           mds_plots_all[[comp]], w = 10, h = 8)
  
  # MDS target genes
  mds_plot <- create_mds_plot_target(
    expr_matrix, gender_map, comp, day_colors, target_info, mds_target_xlim, mds_target_ylim)
  if (!is.null(mds_plot)) {
    mds_plots_target[[comp]] <- mds_plot
    save_vec(paste0("DGE_plots_target_genes/MDS_", comp),
             mds_plots_target[[comp]], w = 10, h = 8)
  }
  
  # Volcano
  volcano_plots[[comp]] <- create_volcano_plot(
    data, comp, target_info, volcano_xlim, volcano_ylim)
  for (dir in c("DGE_plots_all_genes", "DGE_plots_target_genes")) {
    save_vec(paste0(dir, "/Volcano_", comp),
             volcano_plots[[comp]], w = 9, h = 10)
  }
  
  # MA
  ma_plots[[comp]] <- create_ma_plot(data, comp, target_info, ma_xlim, ma_ylim)
  for (dir in c("DGE_plots_all_genes", "DGE_plots_target_genes")) {
    save_vec(paste0(dir, "/MA_", comp),
             ma_plots[[comp]], w = 8, h = 7)
  }
}
cat("\n")


# 8. COMBINED PLOTS WITH SHARED AXIS LABELS

cat("STEP 4: Creating combined plots\n")
cat(rep("-", 60), "\n", sep = "")

# ---- Combined MDS (All genes) ----
cat("  - Combined MDS (all genes)...\n")
combined_mds_all <- make_combined_with_shared_axes(
  mds_plots_all, comparisons,
  x_label = "Leading logFC dim 1",
  y_label  = "Leading logFC dim 2"
)
save_vec("DGE_plots_all_genes/Combined_MDS_All", combined_mds_all, w = 31, h = 17)

# ---- Combined MDS (Target genes) ----
if (length(mds_plots_target) == 6) {
  cat("  - Combined MDS (target genes)...\n")
  combined_mds_target <- make_combined_with_shared_axes(
    mds_plots_target, comparisons,
    x_label = "Leading logFC dim 1",
    y_label  = "Leading logFC dim 2"
  )
  save_vec("DGE_plots_target_genes/Combined_MDS_Target", combined_mds_target, w = 31, h = 17)
}

# ---- Combined Volcano ----
cat("  - Combined Volcano...\n")
combined_volcano <- make_combined_with_shared_axes(
  volcano_plots, comparisons,
  x_label = "Log2 fold change",
  y_label  = "-Log10 P-value"
)
for (dir in c("DGE_plots_all_genes", "DGE_plots_target_genes")) {
  save_vec(paste0(dir, "/Combined_Volcano_All"), combined_volcano, w = 28, h = 17)
}

# ---- Combined MA ----
cat("  - Combined MA...\n")
combined_ma <- make_combined_with_shared_axes(
  ma_plots, comparisons,
  x_label = "Log2 Counts Per Million (LogCPM)",
  y_label  = "Log2 Fold Change (LogFC)"
)
for (dir in c("DGE_plots_all_genes", "DGE_plots_target_genes")) {
  save_vec(paste0(dir, "/Combined_MA_All"), combined_ma, w = 25, h = 15)
}

# 9. STANDALONE HORIZONTAL MDS LEGEND (saved separately)
cat("  - Standalone MDS legend...\n")

legend_data <- data.frame(
  Day = factor(names(day_colors), levels = names(day_colors)),
  x   = seq_along(day_colors),
  y   = rep(1, length(day_colors))
)

p_leg <- ggplot(legend_data, aes(x = x, y = y, color = Day)) +
  geom_point(size = 5, shape = 16) +
  scale_color_manual(values = day_colors, name = "Day") +
  geom_point(aes(shape = "F"), size = 5, color = "black", x = -Inf, y = -Inf) +
  geom_point(aes(shape = "M"), size = 5, color = "black", x = -Inf, y = -Inf) +
  scale_shape_manual(values = c("F" = 16, "M" = 17), name = "Sex") +
  guides(
    color = guide_legend(title = "Day", direction = "horizontal", nrow = 1,
                         override.aes = list(size = 5, shape = 16)),
    shape = guide_legend(title = "Sex", direction = "horizontal", nrow = 1,
                         override.aes = list(size = 5, color = "black"))
  ) +
  theme_void() +
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.box       = "horizontal",
    legend.title     = element_text(size = 16, face = "bold", color = "black"),
    legend.text      = element_text(size = 14, face = "bold", color = "black"),
    legend.spacing.x = unit(0.3, "cm"),
    legend.margin    = margin(5, 5, 5, 5)
  )

tmp     <- ggplot_gtable(ggplot_build(p_leg))
leg_idx <- which(sapply(tmp$grobs, function(g) g$name) == "guide-box")
mds_legend_plot <- ggdraw(tmp$grobs[[leg_idx]])

for (dir in c("DGE_plots_all_genes", "DGE_plots_target_genes")) {
  save_vec(paste0(dir, "/MDS_Legend_Horizontal"), mds_legend_plot, w = 14, h = 1.8)
}





##VENN DIAGRAMS
# Load required libraries
library(readxl)
library(writexl)
library(ggplot2)
library(ggvenn)
library(eulerr)
library(dplyr)
library(grid)

# ============================================
# READ DATA
# ============================================
data <- read_excel("normalized_combined.xlsx")

# Define comparisons
comparisons_all <- c("d0-d1", "d28-d29", "d56-d57", "d0-d28", "d0-d56", "d0-d84")
short_term <- c("d0-d1", "d28-d29", "d56-d57")
long_term  <- c("d0-d28", "d0-d56", "d0-d84")

# Create output directory
dir.create("Venn_diagrams", showWarnings = FALSE)


day_colors <- c(
  'd0'  = "#779ecb",  # light blue  — absolute starting point
  'd1'  = "#003399",  # deep blue   — replicate 1
  'd28' = "#388E3C",  # green       — replicate 2
  'd29' = "#1B5E20",  # dark green  — replicate 2 post
  'd56' = "#F9A825",  # amber       — replicate 3
  'd57' = "#E65100",  # burnt orange— replicate 3 post
  'd84' = "#800000"   # dark red    — absolute end
)

# Venn 1: short-term  — d1, d29, d57
color_venn1 <- unname(day_colors[c('d1', 'd29', 'd57')])

# Venn 2: long-term vs d0 — d1, d28, d56, d84
color_venn2 <- unname(day_colors[c('d1', 'd28', 'd56', 'd84')])

# Venn 3 & 5: all comparisons euler — d1, d29, d57, d28, d56, d84
color_euler <- unname(day_colors[c('d1', 'd29', 'd57', 'd28', 'd56', 'd84')])

# Venn 4: long-term only — d28, d56, d84
color_venn4 <- unname(day_colors[c('d28', 'd56', 'd84')])

# Venn 6: TR long-term vs d0 — d1, d28, d56, d84
color_venn6 <- unname(day_colors[c('d1', 'd28', 'd56', 'd84')])


# HELPER FUNCTIONS

format_comparison <- function(comp) {
  days <- strsplit(comp, "-")[[1]]
  paste0(days[2], " Vs ", days[1])
}

pad_list <- function(gene_list) {
  max_len <- max(sapply(gene_list, length))
  lapply(gene_list, function(x) {
    c(x, rep(NA, max_len - length(x)))
  })
}

make_text_bold <- function() {
  grid.force()
  all_grobs <- grid.ls(grobs = TRUE, print = FALSE)
  for(i in seq_along(all_grobs$name)) {
    if(grepl("text", all_grobs$name[i], ignore.case = TRUE)) {
      tryCatch({
        grid.edit(all_grobs$name[i], grep = TRUE, global = TRUE,
                  gp = gpar(fontface = "bold", col = "black", cex = 1.2))
      }, error = function(e) {})
    }
  }
}


# VENN 1: SHORT-TERM P-VALUE < 0.05

cat("Creating Venn 1: Short-term P-value < 0.05...\n")

genes_d0d1_pval   <- data$hgnc_symbol[!is.na(data$`PValue_d0-d1`)   & data$`PValue_d0-d1`   < 0.05]
genes_d28d29_pval <- data$hgnc_symbol[!is.na(data$`PValue_d28-d29`) & data$`PValue_d28-d29` < 0.05]
genes_d56d57_pval <- data$hgnc_symbol[!is.na(data$`PValue_d56-d57`) & data$`PValue_d56-d57` < 0.05]

overlap_1_all <- list(
  "d1_Vs_d0"         = genes_d0d1_pval,
  "d29_Vs_d28"       = genes_d28d29_pval,
  "d57_Vs_d56"       = genes_d56d57_pval,
  "d1_d29_overlap"   = intersect(genes_d0d1_pval, genes_d28d29_pval),
  "d1_d57_overlap"   = intersect(genes_d0d1_pval, genes_d56d57_pval),
  "d29_d57_overlap"  = intersect(genes_d28d29_pval, genes_d56d57_pval),
  "All_three_overlap" = Reduce(intersect, list(genes_d0d1_pval, genes_d28d29_pval, genes_d56d57_pval))
)

venn_data_1 <- list(
  temp1 = genes_d0d1_pval,
  temp2 = genes_d28d29_pval,
  temp3 = genes_d56d57_pval
)
names(venn_data_1) <- c(
  paste0(format_comparison("d0-d1"),   "\n(", length(genes_d0d1_pval),   " genes)"),
  paste0(format_comparison("d28-d29"), "\n(", length(genes_d28d29_pval), " genes)"),
  paste0(format_comparison("d56-d57"), "\n(", length(genes_d56d57_pval), " genes)")
)

venn_plot_1 <- ggvenn(
  venn_data_1,
  fill_color      = color_venn1,
  fill_alpha      = 0.3,
  stroke_size     = 2,
  stroke_color    = "black",
  set_name_size   = 7,
  text_size       = 7,
  show_percentage = FALSE,
  text_color      = "black",
  set_name_color  = "black"
) +
  theme_void() +
  theme(
    plot.title      = element_text(size = 20, face = "bold", color = "black",
                                   family = "Helvetica", hjust = 0.5, margin = margin(t = 15, b = 25)),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = unit(c(1, 1, 2, 1), "cm")
  ) +
  labs(title = expression(bold("Short-term comparisons: Genes with P-value < 0.05")))

png("Venn_diagrams/Venn_1_short_term_pval.png", width = 12, height = 11,
    units = "in", res = 300, bg = "white")
print(venn_plot_1)
make_text_bold()
dev.off()

svg("Venn_diagrams/Venn_1_short_term_pval.svg", width = 12, height = 11, bg = "white")
print(venn_plot_1)
make_text_bold()
dev.off()


# VENN 2: LONG-TERM VS D0 - FDR < 0.05

cat("Creating Venn 2: Long-term vs d0 FDR < 0.05...\n")

genes_d0d1_fdr  <- data$hgnc_symbol[!is.na(data$`FDR_d0-d1`)  & data$`FDR_d0-d1`  < 0.05]
genes_d0d28_fdr <- data$hgnc_symbol[!is.na(data$`FDR_d0-d28`) & data$`FDR_d0-d28` < 0.05]
genes_d0d56_fdr <- data$hgnc_symbol[!is.na(data$`FDR_d0-d56`) & data$`FDR_d0-d56` < 0.05]
genes_d0d84_fdr <- data$hgnc_symbol[!is.na(data$`FDR_d0-d84`) & data$`FDR_d0-d84` < 0.05]

overlap_2_all <- list(
  "d1_Vs_d0"        = genes_d0d1_fdr,
  "d28_Vs_d0"       = genes_d0d28_fdr,
  "d56_Vs_d0"       = genes_d0d56_fdr,
  "d84_Vs_d0"       = genes_d0d84_fdr,
  "d1_d28_overlap"  = intersect(genes_d0d1_fdr, genes_d0d28_fdr),
  "d1_d56_overlap"  = intersect(genes_d0d1_fdr, genes_d0d56_fdr),
  "d1_d84_overlap"  = intersect(genes_d0d1_fdr, genes_d0d84_fdr),
  "d28_d56_overlap" = intersect(genes_d0d28_fdr, genes_d0d56_fdr),
  "d28_d84_overlap" = intersect(genes_d0d28_fdr, genes_d0d84_fdr),
  "d56_d84_overlap" = intersect(genes_d0d56_fdr, genes_d0d84_fdr),
  "All_four_overlap" = Reduce(intersect, list(genes_d0d1_fdr, genes_d0d28_fdr,
                                              genes_d0d56_fdr, genes_d0d84_fdr))
)

venn_data_2 <- list(
  temp1 = genes_d0d1_fdr,
  temp2 = genes_d0d28_fdr,
  temp3 = genes_d0d56_fdr,
  temp4 = genes_d0d84_fdr
)
names(venn_data_2) <- c(
  paste0(format_comparison("d0-d1"),  "\n(", length(genes_d0d1_fdr),  " genes)"),
  paste0(format_comparison("d0-d28"), "\n(", length(genes_d0d28_fdr), " genes)"),
  paste0(format_comparison("d0-d56"), "\n(", length(genes_d0d56_fdr), " genes)"),
  paste0(format_comparison("d0-d84"), "\n(", length(genes_d0d84_fdr), " genes)")
)

venn_plot_2 <- ggvenn(
  venn_data_2,
  fill_color      = color_venn2,
  fill_alpha      = 0.3,
  stroke_size     = 2,
  stroke_color    = "black",
  set_name_size   = 7,
  text_size       = 7,
  show_percentage = FALSE,
  text_color      = "black",
  set_name_color  = "black"
) +
  theme_void() +
  theme(
    plot.title      = element_text(size = 20, face = "bold", color = "black",
                                   family = "Helvetica", hjust = 0.5, margin = margin(t = 15, b = 25)),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = unit(c(1, 1.5, 2, 1.5), "cm")
  ) +
  labs(title = expression(bold("Long-term vs d0-d1 comparisons: Genes with FDR < 0.05")))

png("Venn_diagrams/Venn_2_longterm_vs_d0_fdr.png", width = 14, height = 12,
    units = "in", res = 300, bg = "white")
print(venn_plot_2)
make_text_bold()
dev.off()

svg("Venn_diagrams/Venn_2_longterm_vs_d0_fdr.svg", width = 14, height = 12, bg = "white")
print(venn_plot_2)
make_text_bold()
dev.off()


# VENN 3: ALL COMPARISONS - P-VALUE < 0.05

cat("Creating Venn 3: All comparisons P-value < 0.05...\n")

genes_all_pval <- list()
for (comp in comparisons_all) {
  pval_col <- paste0("PValue_", comp)
  genes_all_pval[[comp]] <- data$hgnc_symbol[!is.na(data[[pval_col]]) & data[[pval_col]] < 0.05]
}

overlap_3_all <- genes_all_pval
names(overlap_3_all) <- sapply(comparisons_all, format_comparison)
overlap_3_all[["All_six_overlap"]] <- Reduce(intersect, genes_all_pval)

venn_data_3_euler <- genes_all_pval
names(venn_data_3_euler) <- sapply(comparisons_all, format_comparison)
fit_3 <- euler(venn_data_3_euler)

png("Venn_diagrams/Venn_3_all_comparisons_pval.png", width = 14, height = 12,
    units = "in", res = 300, bg = "white")
par(mar = c(3, 3, 5, 3))
plot(fit_3,
     fills      = list(fill = color_euler, alpha = 0.3),
     edges      = list(col = "black", lwd = 2),
     quantities = list(type = "counts", fontface = "bold", cex = 2, col = "black"),
     labels     = list(fontface = "bold", cex = 2, col = "black"),
     main       = list(label = "All comparisons: Genes with P-value < 0.05",
                       fontface = "bold", cex = 2, col = "black"))
dev.off()

svg("Venn_diagrams/Venn_3_all_comparisons_pval.svg", width = 14, height = 12, bg = "white")
par(mar = c(3, 3, 5, 3))
plot(fit_3,
     fills      = list(fill = color_euler, alpha = 0.3),
     edges      = list(col = "black", lwd = 2),
     quantities = list(type = "counts", fontface = "bold", cex = 2, col = "black"),
     labels     = list(fontface = "bold", cex = 2, col = "black"),
     main       = list(label = "All comparisons: Genes with P-value < 0.05",
                       fontface = "bold", cex = 2, col = "black"))
dev.off()


# VENN 4: LONG-TERM ONLY - P-VALUE < 0.05

cat("Creating Venn 4: Long-term comparisons P-value < 0.05...\n")

genes_d0d28_pval <- data$hgnc_symbol[!is.na(data$`PValue_d0-d28`) & data$`PValue_d0-d28` < 0.05]
genes_d0d56_pval <- data$hgnc_symbol[!is.na(data$`PValue_d0-d56`) & data$`PValue_d0-d56` < 0.05]
genes_d0d84_pval <- data$hgnc_symbol[!is.na(data$`PValue_d0-d84`) & data$`PValue_d0-d84` < 0.05]

overlap_4_all <- list(
  "d28_Vs_d0"        = genes_d0d28_pval,
  "d56_Vs_d0"        = genes_d0d56_pval,
  "d84_Vs_d0"        = genes_d0d84_pval,
  "d28_d56_overlap"  = intersect(genes_d0d28_pval, genes_d0d56_pval),
  "d28_d84_overlap"  = intersect(genes_d0d28_pval, genes_d0d84_pval),
  "d56_d84_overlap"  = intersect(genes_d0d56_pval, genes_d0d84_pval),
  "All_three_overlap" = Reduce(intersect, list(genes_d0d28_pval, genes_d0d56_pval, genes_d0d84_pval))
)

venn_data_4 <- list(
  temp1 = genes_d0d28_pval,
  temp2 = genes_d0d56_pval,
  temp3 = genes_d0d84_pval
)
names(venn_data_4) <- c(
  paste0(format_comparison("d0-d28"), "\n(", length(genes_d0d28_pval), " genes)"),
  paste0(format_comparison("d0-d56"), "\n(", length(genes_d0d56_pval), " genes)"),
  paste0(format_comparison("d0-d84"), "\n(", length(genes_d0d84_pval), " genes)")
)

venn_plot_4 <- ggvenn(
  venn_data_4,
  fill_color      = color_venn4,
  fill_alpha      = 0.3,
  stroke_size     = 2,
  stroke_color    = "black",
  set_name_size   = 7,
  text_size       = 7,
  show_percentage = FALSE,
  text_color      = "black",
  set_name_color  = "black"
) +
  theme_void() +
  theme(
    plot.title      = element_text(size = 20, face = "bold", color = "black",
                                   family = "Helvetica", hjust = 0.5, margin = margin(t = 15, b = 25)),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = unit(c(1, 1, 2, 1), "cm")
  ) +
  labs(title = expression(bold("Long-term comparisons: Genes with P-value < 0.05")))

png("Venn_diagrams/Venn_4_longterm_only_pval.png", width = 12, height = 11,
    units = "in", res = 300, bg = "white")
print(venn_plot_4)
make_text_bold()
dev.off()

svg("Venn_diagrams/Venn_4_longterm_only_pval.svg", width = 12, height = 11, bg = "white")
print(venn_plot_4)
make_text_bold()
dev.off()


# VENN 5: ADAPTIVE SIGNIFICANCE

cat("Creating Venn 5: All comparisons - Adaptive significance...\n")

genes_all_adaptive <- list()
criteria <- c()
for (comp in comparisons_all) {
  fdr_col  <- paste0("FDR_",    comp)
  pval_col <- paste0("PValue_", comp)
  fdr_genes <- data$hgnc_symbol[!is.na(data[[fdr_col]]) & data[[fdr_col]] < 0.05]
  if (length(fdr_genes) > 0) {
    genes_all_adaptive[[comp]] <- fdr_genes
    criteria[comp] <- "FDR"
  } else {
    genes_all_adaptive[[comp]] <- data$hgnc_symbol[!is.na(data[[pval_col]]) & data[[pval_col]] < 0.05]
    criteria[comp] <- "Pval"
  }
}

overlap_5_all <- genes_all_adaptive
names(overlap_5_all) <- sapply(comparisons_all, function(comp) {
  paste0(format_comparison(comp), "_", criteria[comp])
})
overlap_5_all[["All_six_overlap"]] <- Reduce(intersect, genes_all_adaptive)

venn_data_5_euler <- genes_all_adaptive
names(venn_data_5_euler) <- sapply(comparisons_all, function(comp) {
  paste0(format_comparison(comp), " (", criteria[comp], ")")
})
fit_5 <- euler(venn_data_5_euler)

png("Venn_diagrams/Venn_5_all_adaptive_significance.png", width = 14, height = 12,
    units = "in", res = 300, bg = "white")
par(mar = c(3, 3, 5, 3))
plot(fit_5,
     fills      = list(fill = color_euler, alpha = 0.3),
     edges      = list(col = "black", lwd = 2),
     quantities = list(type = "counts", fontface = "bold", cex = 2, col = "black"),
     labels     = list(fontface = "bold", cex = 1.8, col = "black"),
     main       = list(label = "All comparisons: Adaptive significance",
                       fontface = "bold", cex = 2, col = "black"))
dev.off()

svg("Venn_diagrams/Venn_5_all_adaptive_significance.svg", width = 14, height = 12, bg = "white")
par(mar = c(3, 3, 5, 3))
plot(fit_5,
     fills      = list(fill = color_euler, alpha = 0.3),
     edges      = list(col = "black", lwd = 2),
     quantities = list(type = "counts", fontface = "bold", cex = 2, col = "black"),
     labels     = list(fontface = "bold", cex = 1.8, col = "black"),
     main       = list(label = "All comparisons: Adaptive significance",
                       fontface = "bold", cex = 2, col = "black"))
dev.off()


# VENN 6: TR FILES

cat("Creating Venn 6: TR files (Transcription Regulators)...\n")

tr_d0d1  <- read_excel("TR_d0d1.xlsx")
tr_d0d28 <- read_excel("TR_d0d28.xlsx")
tr_d0d56 <- read_excel("TR_d0d56.xlsx")
tr_d0d84 <- read_excel("TR_d0d84.xlsx")

genes_tr_d0d1  <- tr_d0d1$hgnc_symbol[!is.na(tr_d0d1$hgnc_symbol)]
genes_tr_d0d28 <- tr_d0d28$hgnc_symbol[!is.na(tr_d0d28$hgnc_symbol)]
genes_tr_d0d56 <- tr_d0d56$hgnc_symbol[!is.na(tr_d0d56$hgnc_symbol)]
genes_tr_d0d84 <- tr_d0d84$hgnc_symbol[!is.na(tr_d0d84$hgnc_symbol)]

overlap_6_all <- list(
  "TR_d1_Vs_d0"       = genes_tr_d0d1,
  "TR_d28_Vs_d0"      = genes_tr_d0d28,
  "TR_d56_Vs_d0"      = genes_tr_d0d56,
  "TR_d84_Vs_d0"      = genes_tr_d0d84,
  "TR_d1_d28_overlap" = intersect(genes_tr_d0d1, genes_tr_d0d28),
  "TR_d1_d56_overlap" = intersect(genes_tr_d0d1, genes_tr_d0d56),
  "TR_d1_d84_overlap" = intersect(genes_tr_d0d1, genes_tr_d0d84),
  "TR_d28_d56_overlap" = intersect(genes_tr_d0d28, genes_tr_d0d56),
  "TR_d28_d84_overlap" = intersect(genes_tr_d0d28, genes_tr_d0d84),
  "TR_d56_d84_overlap" = intersect(genes_tr_d0d56, genes_tr_d0d84),
  "TR_All_four_overlap" = Reduce(intersect, list(genes_tr_d0d1, genes_tr_d0d28,
                                                 genes_tr_d0d56, genes_tr_d0d84))
)

venn_data_6 <- list(
  temp1 = genes_tr_d0d1,
  temp2 = genes_tr_d0d28,
  temp3 = genes_tr_d0d56,
  temp4 = genes_tr_d0d84
)
names(venn_data_6) <- c(
  paste0(format_comparison("d0-d1"),  "\n(", length(genes_tr_d0d1),  " genes)"),
  paste0(format_comparison("d0-d28"), "\n(", length(genes_tr_d0d28), " genes)"),
  paste0(format_comparison("d0-d56"), "\n(", length(genes_tr_d0d56), " genes)"),
  paste0(format_comparison("d0-d84"), "\n(", length(genes_tr_d0d84), " genes)")
)

venn_plot_6 <- ggvenn(
  venn_data_6,
  fill_color      = color_venn6,
  fill_alpha      = 0.3,
  stroke_size     = 2,
  stroke_color    = "black",
  set_name_size   = 7,
  text_size       = 7,
  show_percentage = FALSE,
  text_color      = "black",
  set_name_color  = "black"
) +
  theme_void() +
  theme(
    plot.title      = element_text(size = 20, face = "bold", color = "black",
                                   family = "Helvetica", hjust = 0.5, margin = margin(t = 15, b = 25)),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = unit(c(1, 1.5, 2, 1.5), "cm")
  ) +
  labs(title = expression(bold("Transcription Regulators: Long-term vs d0-d1 comparisons")))

png("Venn_diagrams/Venn_6_TR_longterm_vs_d0.png", width = 14, height = 12,
    units = "in", res = 300, bg = "white")
print(venn_plot_6)
make_text_bold()
dev.off()

svg("Venn_diagrams/Venn_6_TR_longterm_vs_d0.svg", width = 14, height = 12, bg = "white")
print(venn_plot_6)
make_text_bold()
dev.off()


# CREATE EXCEL FILE

cat("\nCreating Excel file with gene overlaps...\n")

overlap_1_df <- as.data.frame(pad_list(overlap_1_all))
overlap_2_df <- as.data.frame(pad_list(overlap_2_all))
overlap_3_df <- as.data.frame(pad_list(overlap_3_all))
overlap_4_df <- as.data.frame(pad_list(overlap_4_all))
overlap_5_df <- as.data.frame(pad_list(overlap_5_all))
overlap_6_df <- as.data.frame(pad_list(overlap_6_all))

write_xlsx(
  list(
    "V1_ShortTerm_Pval"     = overlap_1_df,
    "V2_LongTermVsD0_FDR"   = overlap_2_df,
    "V3_AllComparisons_Pval" = overlap_3_df,
    "V4_LongTermOnly_Pval"  = overlap_4_df,
    "V5_Adaptive_Significance" = overlap_5_df,
    "V6_TR_LongTermVsD0"    = overlap_6_df
  ),
  path = "Venn_diagrams/Venn_Overlaps_All.xlsx"
)


cat("SUCCESS! ALL 6 VENN DIAGRAMS COMPLETE\n")




