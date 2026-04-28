library(ggplot2)
library(dplyr)
library(ggrepel)
library(ggridges)
library(tidyr)
library(scales)
library(viridis)
library(patchwork)
library(stringr)

setwd("C:/Users/splhak/Desktop/phyloPipeTransform")

# --- CONFIGURATION ---
USE_MERGED <- FALSE

if (USE_MERGED) {
  input_file <- "experiment_results/pyclone_merged_K12_S853.tsv"
  output_suffix <- "-merged-EXP8"
} else {
  input_file <- "tree_stuffs/pyclone_non-merged_K12_S853.tsv"
  output_suffix <- "-non-merged-EXP8"
}

# Load Data
df <- read.csv(input_file, sep = "\t")

# Clean and prepare data
df_clean <- df %>%
  filter(!is.na(gene_name) & gene_name != "-1") %>%
  mutate(
    is_driver = as.logical(is_driver),
    cluster_id = as.factor(cluster_id),
    Clonality = ifelse(cp > 0.85, "Clonal", "Subclonal"),
    total_cn = minor_cn + major_cn
  )

# Detect samples
sample_ids <- sort(unique(df_clean$sample_id))
n_samples <- length(sample_ids)
cat(sprintf("[INFO] Detected %d samples: %s\n", n_samples, paste(sample_ids, collapse = ", ")))

# Create short sample labels for cleaner axis text
df_clean <- df_clean %>%
  mutate(
    sample_short = gsub(".*_SU_", "", sample_id) # e.g. "T1-R1", "T1-R2", "T1-R3"
  )
sample_short_ids <- sort(unique(df_clean$sample_short))

# --- Cluster Summary (per-sample aware: use mean CP across samples per mutation) ---
# First get per-mutation mean CP (across all samples), then summarize by cluster
mutation_summary <- df_clean %>%
  group_by(mutation_id, cluster_id) %>%
  summarise(
    mean_cp_across_samples = mean(cp, na.rm = TRUE),
    is_driver = any(is_driver),
    .groups = "drop"
  )

cluster_summary <- mutation_summary %>%
  group_by(cluster_id) %>%
  summarise(
    mean_cp = mean(mean_cp_across_samples),
    n_mutations = n(),
    n_drivers = sum(is_driver)
  ) %>%
  arrange(desc(mean_cp))

df_clean$cluster_id <- factor(df_clean$cluster_id, levels = cluster_summary$cluster_id)

cluster_labels <- cluster_summary %>%
  mutate(
    clonality_status = ifelse(mean_cp > 0.85, " (Clonal)", " (Subclonal)"),
    cluster_label = paste0(cluster_id, clonality_status)
  )

df_clean <- df_clean %>%
  left_join(cluster_labels %>% select(cluster_id, cluster_label), by = "cluster_id")

df_clean$cluster_label <- factor(df_clean$cluster_label, levels = cluster_labels$cluster_label)

# --- Color Palette (Consistent) ---
high_contrast_colors <- c(
  "#aa3b3dff", "#b715d0c0", "#1304b87e", "#fbd425ce", "#4e724cff", "#e4e454ff",
  "#A65628", "#F781BF", "#999999", "#66C2A5", "#FC8D62", "#8DA0CB",
  "#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#0a334fff",
  "#33A02C", "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", "#CAB2D6"
)

n_max_clusters <- 50
master_ids <- as.character(0:n_max_clusters)
master_colors <- rep(high_contrast_colors, length.out = length(master_ids))
names(master_colors) <- master_ids

current_ids <- as.character(unique(df_clean$cluster_id))
current_labels <- as.character(unique(df_clean$cluster_label))

final_color_mapping <- master_colors[current_ids]

for (lbl in current_labels) {
  matching_id <- as.character(df_clean$cluster_id[df_clean$cluster_label == lbl][1])
  if (!is.na(matching_id) && matching_id %in% names(master_colors)) {
    final_color_mapping[lbl] <- master_colors[matching_id]
  }
}

static_fill_scale <- scale_fill_manual(values = final_color_mapping)
static_color_scale <- scale_color_manual(values = final_color_mapping, guide = "none")
static_color_scale_legend <- scale_color_manual(values = final_color_mapping)

common_theme <- theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )


# ==============================================================================
# PLOT 1: CP Distribution per Cluster FACETED BY SAMPLE
# This is the multi-sample generalization of the single-sample violin plot.
# Each column = one sample, showing how cluster CP profiles differ across regions.
# ==============================================================================

# Per-cluster, per-sample summary for annotation
label_data_multi <- df_clean %>%
  group_by(cluster_label, sample_short) %>%
  summarise(
    max_cp = max(cp, na.rm = TRUE),
    n_size = n(),
    mean_cp = mean(cp, na.rm = TRUE),
    .groups = "drop"
  )

p_cp_multi <- ggplot(df_clean, aes(x = cluster_label, y = cp, fill = cluster_id, color = cluster_id)) +
  geom_violin(alpha = 0.6, scale = "width", trim = TRUE, linewidth = 1.2) +
  geom_boxplot(width = 0.2, alpha = 0.8, outlier.shape = NA, color = "grey30") +
  # Annotation: mean CP per cluster per sample
  geom_text(
    data = label_data_multi,
    aes(
      x = cluster_label,
      y = max_cp + 0.06,
      label = paste0("μ=", round(mean_cp, 2))
    ),
    inherit.aes = FALSE,
    size = 2.5, fontface = "italic", color = "gray30"
  ) +
  # Highlight drivers
  geom_point(
    data = filter(df_clean, is_driver),
    aes(x = cluster_label, y = cp),
    shape = 21, size = 2.5, fill = "white", color = "black", stroke = 0.8
  ) +
  geom_text_repel(
    data = filter(df_clean, is_driver),
    aes(label = gene_name, x = cluster_label, y = cp),
    size = 2, fontface = "bold",
    color = "white", bg.color = "black", bg.r = 0.15,
    box.padding = 0.3, point.padding = 0.3,
    max.overlaps = 15, min.segment.length = 0,
    force = 2, segment.color = "grey50", segment.size = 0.3,
    seed = 42
  ) +
  facet_wrap(~sample_short, nrow = 1) +
  static_fill_scale +
  static_color_scale +
  scale_y_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.2)) +
  common_theme +
  labs(
    title = "A. Cellular Prevalence Distribution Across Samples",
    subtitle = "CP violin per cluster, faceted by sample region. White points = driver mutations",
    x = "Cluster",
    y = "Cellular Prevalence (CP)",
    fill = "Cluster"
  ) +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    strip.text = element_text(face = "bold", size = 12)
  )

ggsave(paste0("plot1_cp_multisample_violins", output_suffix, ".png"), p_cp_multi,
  width = 5 * n_samples, height = 7, dpi = 300
)


heatmap_data <- df_clean %>%
  group_by(cluster_label, sample_short) %>%
  summarise(
    mean_cp = mean(cp, na.rm = TRUE),
    n_mutations = n_distinct(mutation_id),
    .groups = "drop"
  )

# Calculate mutation count per cluster for y-axis annotation
cluster_sizes <- mutation_summary %>%
  group_by(cluster_id) %>%
  summarise(n_muts = n(), .groups = "drop")

heatmap_data <- heatmap_data %>%
  left_join(
    cluster_labels %>% select(cluster_id, cluster_label),
    by = "cluster_label"
  )

p_heatmap <- ggplot(heatmap_data, aes(x = sample_short, y = cluster_label, fill = mean_cp)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(
    aes(label = round(mean_cp, 2)),
    size = 3.5, color = "black", fontface = "bold"
  ) +
  scale_fill_gradient2(
    low = "#2166ac", mid = "#f7f7f7", high = "#b2182b",
    midpoint = 0.5, limits = c(0, 1),
    name = "Mean CP"
  ) +
  scale_y_discrete(limits = rev(levels(df_clean$cluster_label))) +
  common_theme +
  labs(
    title = "B. Cluster × Sample CP Heatmap",
    subtitle = "Mean cellular prevalence per cluster per sample region",
    x = "Sample Region",
    y = "Cluster"
  ) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11, face = "bold"),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank()
  )

ggsave(paste0("plot2_cp_heatmap", output_suffix, ".png"), p_heatmap,
  width = max(6, 2 + n_samples * 1.5), height = max(5, 1 + length(current_ids) * 0.6), dpi = 300
)


# PLOT 3: Cluster Assignment Probability Ridgeline (per sample)


p_ridge_multi <- ggplot(df_clean, aes(
  x = cluster_assignment_prob,
  y = cluster_label,
  fill = cluster_label
)) +
  geom_density_ridges(alpha = 0.7, color = "white", scale = 1.4) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_y_discrete(limits = rev(levels(df_clean$cluster_label))) +
  # facet_wrap(~sample_short, nrow = 1) +
  static_fill_scale +
  common_theme +
  labs(
    title = "C. Cluster Assignment Probability",
    x = "Assignment Probability",
    y = "Cluster"
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 12)
  )

ggsave(paste0("plot3_assignment_prob_ridge", output_suffix, ".png"), p_ridge_multi,
  width = 5 * n_samples, height = 6, dpi = 300
)

# PLOT 4: CCF Manhattan Plot FACETED BY SAMPLE

plot_df <- df_clean %>%
  mutate(
    chr_str = str_split(mutation_id, "_", simplify = TRUE)[, 1],
    pos = as.numeric(str_split(mutation_id, "_", simplify = TRUE)[, 2]),
    chr_num = gsub("chr", "", chr_str),
    chr_num = case_when(
      chr_num == "X" ~ 23,
      chr_num == "Y" ~ 24,
      chr_num == "MT" ~ 25,
      TRUE ~ as.numeric(chr_num)
    )
  ) %>%
  arrange(chr_num, pos)

data_cum <- plot_df %>%
  group_by(chr_num) %>%
  summarise(max_bp = max(pos)) %>%
  mutate(bp_add = lag(cumsum(as.numeric(max_bp)), default = 0)) %>%
  select(chr_num, bp_add)

plot_df_manhattan <- plot_df %>%
  inner_join(data_cum, by = "chr_num") %>%
  mutate(pos_cum = pos + bp_add)

axis_set <- plot_df_manhattan %>%
  group_by(chr_num) %>%
  summarize(center = mean(pos_cum))

bg_rects <- data_cum %>%
  mutate(
    xmax = lead(bp_add, default = max(plot_df_manhattan$pos_cum)),
    xmin = bp_add,
    fill_val = ifelse(chr_num %% 2 == 0, "A", "B")
  )

p_manhattan_multi <- ggplot() +
  geom_rect(
    data = bg_rects,
    aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1.1, fill = fill_val),
    alpha = 0.1, show.legend = FALSE
  ) +
  scale_fill_manual(values = c("A" = "grey80", "B" = "white")) +
  geom_point(
    data = filter(plot_df_manhattan, !is_driver),
    aes(x = pos_cum, y = cp, color = cluster_label),
    alpha = 0.7, size = 1.2
  ) +
  geom_point(
    data = filter(plot_df_manhattan, is_driver),
    aes(x = pos_cum, y = cp),
    shape = 21, size = 1.5, fill = "white", color = "black", stroke = 0.5
  ) +
  geom_text_repel(
    data = filter(plot_df_manhattan, is_driver),
    aes(x = pos_cum, y = cp, label = gene_name),
    size = 2, fontface = "bold",
    color = "white", bg.color = "black", bg.r = 0.15,
    box.padding = 0.3, point.padding = 0.3,
    min.segment.length = 0, max.overlaps = 10,
    segment.color = "grey50", segment.size = 0.3,
    seed = 42
  ) +
  facet_wrap(~sample_short, ncol = 1, strip.position = "right") +
  scale_x_continuous(label = axis_set$chr_num, breaks = axis_set$center) +
  scale_y_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.25)) +
  static_color_scale_legend +
  common_theme +
  labs(
    title = "D. CCF Genomic Context by Sample Region",
    subtitle = "Cellular prevalence across the genome, per sample",
    x = "Chromosome",
    y = "Cellular Prevalence (CP)",
    color = "Cluster"
  ) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    legend.position = "bottom",
    strip.text.y.right = element_text(angle = 0, face = "bold", size = 11),
    panel.spacing.y = unit(1.5, "lines")
  )

# ggsave(paste0("plot4_manhattan_multisample", output_suffix, ".png"), p_manhattan_multi,
#   width = 14, height = 3.5 * n_samples, dpi = 300
# )


# PLOT 5: CNA Faceted by Cluster (original style, unchanged; uses all samples pooled)


cn_segments <- plot_df_manhattan %>%
  group_by(chr_num) %>%
  summarise(
    median_cn = median(total_cn, na.rm = TRUE),
    min_cum = min(pos_cum),
    max_cum = max(pos_cum)
  )

p_cna <- ggplot(plot_df_manhattan) +
  geom_rect(
    data = bg_rects,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = fill_val),
    alpha = 0.1, show.legend = FALSE
  ) +
  scale_fill_manual(values = c("A" = "grey80", "B" = "white")) +
  geom_hline(yintercept = 1.8, linetype = "dashed", color = "red", alpha = 0.7) +
  geom_point(aes(x = pos_cum, y = total_cn, color = cluster_label),
    alpha = 0.8, size = 1.5
  ) +
  geom_point(
    data = filter(plot_df_manhattan, is_driver),
    aes(x = pos_cum, y = total_cn),
    shape = 21, size = 1.5, fill = "white", color = "black", stroke = 0.5
  ) +
  facet_wrap(~cluster_label, ncol = 1, strip.position = "right") +
  scale_x_continuous(label = axis_set$chr_num, breaks = axis_set$center) +
  scale_y_continuous(
    breaks = seq(0, max(plot_df_manhattan$total_cn, na.rm = T) + 1, 1),
    name = "Total Copy Number (Minor CN + Major CN)"
  ) +
  static_color_scale_legend +
  common_theme +
  labs(
    title = "E. CNA Genomic Context by Cluster",
    subtitle = "Total Copy Number of mutations by assigned cluster",
    x = "Chromosome",
    color = "Cluster"
  ) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    legend.position = "none",
    strip.text.y.right = element_text(angle = 0, face = "bold"),
    panel.spacing.y = unit(2, "lines")
  )

# ggsave(paste0("plot5_cluster_cna_faceted", output_suffix, ".png"), p_cna, width = 12, height = 9, dpi = 300)


# PLOT 6: VAF Distribution Faceted by Sample (generalized from original p1)

label_data_vaf <- df_clean %>%
  group_by(cluster_label, sample_short) %>%
  summarise(
    max_vaf = max(expected_vaf, na.rm = TRUE),
    n_size = n(),
    mean_cp = mean(cp, na.rm = TRUE),
    .groups = "drop"
  )

p_vaf_multi <- ggplot(df_clean, aes(x = cluster_label, y = expected_vaf, fill = cluster_id)) +
  geom_violin(alpha = 0.6, scale = "width") +
  geom_boxplot(width = 0.2, alpha = 0.8, outlier.shape = NA) +
  geom_text(
    data = label_data_vaf,
    aes(
      x = cluster_label,
      y = max_vaf + 0.05,
      label = paste0("n=", n_size)
    ),
    inherit.aes = FALSE,
    size = 2.2, fontface = "italic", color = "gray30"
  ) +
  geom_point(
    data = filter(df_clean, is_driver),
    aes(x = cluster_label, y = expected_vaf),
    shape = 21, size = 2.5, fill = "white", color = "black", stroke = 0.8
  ) +
  geom_text_repel(
    data = filter(df_clean, is_driver),
    aes(label = gene_name, x = cluster_label, y = expected_vaf),
    size = 2, fontface = "bold",
    color = "white", bg.color = "black", bg.r = 0.15,
    box.padding = 0.3, point.padding = 0.3,
    max.overlaps = 15, min.segment.length = 0,
    force = 2, segment.color = "grey50", segment.size = 0.3,
    seed = 42
  ) +
  facet_wrap(~sample_short, nrow = 1) +
  static_fill_scale +
  static_color_scale +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)), breaks = seq(0, 1, 0.2)) +
  common_theme +
  labs(
    title = "F. VAF Distribution Across Samples",
    subtitle = "Expected VAF per cluster, faceted by sample region",
    x = "Cluster",
    y = "Expected VAF",
    fill = "Cluster"
  ) +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    strip.text = element_text(face = "bold", size = 12)
  )

ggsave(paste0("plot6_vaf_multisample", output_suffix, ".png"), p_vaf_multi,
  width = 5 * n_samples, height = 7, dpi = 300
)

# COMPOSITE DASHBOARD: Heatmap + CP Violins + Manhattan

composite <- (p_heatmap | p_ridge_multi) /
  p_cp_multi +
  plot_layout(heights = c(1, 1.5)) +
  plot_annotation(
    title = "Multi-Sample Subclonal Reconstruction Dashboard",
    theme = theme(plot.title = element_text(size = 18, face = "bold"))
  )

ggsave(paste0("Subclonal_QC_Dashboard_multisample", output_suffix, ".png"), composite,
  width = max(14, 5 * n_samples), height = 14, dpi = 300
)

cat("\nPlots saved successfully!\n")
