#!/usr/bin/env Rscript

# Plot LRM boxplot + jitter with significance brackets from pairwise stats table.
#
# Required inputs:
# 1) Consolidated LRM CSV (columns: lrm, category, ...)
# 2) Pairwise stats CSV produced by lrm_category_stats.py
#
# Example:
# Rscript plot_lrm_boxplot_significance.R \
#   --lrm-csv /path/gene_tree_lrm_consolidated.csv \
#   --pairwise-csv /path/lrm_pairwise_dunn_full.csv \
#   --out /path/lrm_boxplot_with_significance.png \
#   --mode one_sided \
#   --adjust holm \
#   --alpha 0.05 \
#   --max-brackets 40

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
  library(readr)
})

parse_args <- function(x) {
  if (length(x) %% 2 != 0) {
    stop("Arguments must be provided as --key value pairs.")
  }
  out <- list()
  i <- 1
  while (i <= length(x)) {
    key <- x[i]
    val <- x[i + 1]
    if (!startsWith(key, "--")) {
      stop(paste0("Expected '--key', got: ", key))
    }
    key <- substring(key, 3)
    out[[key]] <- val
    i <- i + 2
  }
  out
}

arg_or <- function(args, key, default = NULL, required = FALSE) {
  if (!is.null(args[[key]])) return(args[[key]])
  if (required) stop(paste0("Missing required argument --", key))
  default
}

as_bool <- function(x, default = FALSE) {
  if (is.null(x)) return(default)
  lx <- tolower(x)
  lx %in% c("true", "t", "1", "yes", "y")
}

as_num <- function(x, default) {
  if (is.null(x)) return(default)
  as.numeric(x)
}

stars_from_p <- function(p) {
  ifelse(
    p <= 1e-4, "****",
    ifelse(
      p <= 1e-3, "***",
      ifelse(
        p <= 1e-2, "**",
        ifelse(p <= 0.05, "*", "ns")
      )
    )
  )
}

args <- parse_args(commandArgs(trailingOnly = TRUE))

lrm_csv <- arg_or(args, "lrm-csv", required = TRUE)
pairwise_csv <- arg_or(args, "pairwise-csv", required = TRUE)
out_path <- arg_or(args, "out", required = TRUE)

mode <- arg_or(args, "mode", default = "one_sided")      # one_sided | two_sided
adjust <- arg_or(args, "adjust", default = "holm")       # holm | bh
alpha <- as_num(arg_or(args, "alpha", default = "0.05"), 0.05)
max_brackets <- as.integer(as_num(arg_or(args, "max-brackets", default = "40"), 40))
exclude_low_n <- as_bool(arg_or(args, "exclude-low-n", default = "true"), TRUE)
label_style <- arg_or(args, "label-style", default = "stars_p")  # stars | p | stars_p
order_by <- arg_or(args, "order-by", default = "median_desc")    # median_desc | median_asc | n_desc | alpha
min_n <- as.integer(as_num(arg_or(args, "min-n", default = "1"), 1))

if (!mode %in% c("one_sided", "two_sided")) {
  stop("--mode must be one of: one_sided, two_sided")
}
if (!adjust %in% c("holm", "bh")) {
  stop("--adjust must be one of: holm, bh")
}

df <- readr::read_csv(lrm_csv, show_col_types = FALSE) %>%
  mutate(
    lrm = as.numeric(lrm),
    category = as.character(category)
  ) %>%
  filter(!is.na(lrm), !is.na(category), category != "")

if (nrow(df) == 0) {
  stop("No valid rows after filtering lrm/category.")
}

cat_stats <- df %>%
  group_by(category) %>%
  summarise(
    n = n(),
    median_lrm = median(lrm),
    .groups = "drop"
  ) %>%
  filter(n >= min_n)

if (nrow(cat_stats) < 2) {
  stop("Need at least two categories after --min-n filtering.")
}

valid_categories <- cat_stats$category
df <- df %>% filter(category %in% valid_categories)

levels_cat <- switch(
  order_by,
  "median_desc" = cat_stats %>% arrange(desc(median_lrm), desc(n), category) %>% pull(category),
  "median_asc" = cat_stats %>% arrange(median_lrm, desc(n), category) %>% pull(category),
  "n_desc" = cat_stats %>% arrange(desc(n), desc(median_lrm), category) %>% pull(category),
  "alpha" = sort(valid_categories),
  cat_stats %>% arrange(desc(median_lrm), desc(n), category) %>% pull(category)
)

df$category <- factor(df$category, levels = levels_cat)

pair <- readr::read_csv(pairwise_csv, show_col_types = FALSE)

if (!all(c("category_1", "category_2", "low_n_flag") %in% colnames(pair))) {
  stop("Pairwise CSV must contain columns: category_1, category_2, low_n_flag")
}

pair <- pair %>%
  mutate(
    category_1 = as.character(category_1),
    category_2 = as.character(category_2),
    low_n_flag = tolower(as.character(low_n_flag)) %in% c("true", "t", "1")
  ) %>%
  filter(category_1 %in% valid_categories, category_2 %in% valid_categories)

if (mode == "one_sided") {
  p_col <- ifelse(adjust == "holm", "p_one_sided_1_gt_2_holm", "p_one_sided_1_gt_2_bh")
  sig_col <- p_col
  direction_note <- "one-sided (category_1 > category_2)"
} else {
  p_col <- ifelse(adjust == "holm", "p_two_sided_holm", "p_two_sided_bh")
  sig_col <- p_col
  direction_note <- "two-sided"
}

if (!p_col %in% colnames(pair)) {
  stop(paste0("Could not find p-value column in pairwise table: ", p_col))
}

sig <- pair %>%
  filter(!is.na(.data[[p_col]]), .data[[p_col]] <= alpha)

if (exclude_low_n) {
  sig <- sig %>% filter(!low_n_flag)
}

if (nrow(sig) > 0) {
  sig <- sig %>%
    arrange(.data[[p_col]], desc(abs(median_diff_1_minus_2))) %>%
    head(max_brackets)

  p_used <- sig[[p_col]]
  stars <- stars_from_p(p_used)
  label <- if (label_style == "stars") {
    stars
  } else if (label_style == "p") {
    sprintf("adj.p=%.2g", p_used)
  } else {
    paste0(stars, "\n", sprintf("adj.p=%.2g", p_used))
  }

  y_min <- min(df$lrm, na.rm = TRUE)
  y_max <- max(df$lrm, na.rm = TRUE)
  y_rng <- max(1e-6, y_max - y_min)
  step <- max(0.03 * y_rng, 0.02)
  y_start <- y_max + step
  y_pos <- y_start + step * (seq_len(nrow(sig)) - 1L)

  bracket_df <- sig %>%
    transmute(
      group1 = category_1,
      group2 = category_2,
      y.position = y_pos,
      label = label,
      p_adj = .data[[p_col]]
    )
} else {
  bracket_df <- data.frame(group1 = character(), group2 = character(), y.position = numeric(), label = character(), p_adj = numeric())
}

title_txt <- "Normalized LRM by Category"
subtitle_txt <- paste0(
  "Brackets: ", direction_note,
  ", adjusted p (", adjust, ") <= ", alpha,
  ifelse(exclude_low_n, ", low_n excluded", ", low_n retained"),
  "; brackets shown: ", nrow(bracket_df)
)

plt <- ggplot(df, aes(x = category, y = lrm, fill = category)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.80, color = "grey20") +
  geom_jitter(width = 0.16, alpha = 0.25, size = 1.2, color = "grey10") +
  labs(
    title = title_txt,
    subtitle = subtitle_txt,
    x = "Category",
    y = "Normalized LRM"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold")
  )

if (nrow(bracket_df) > 0) {
  y_top <- max(bracket_df$y.position) + 0.03
  plt <- plt +
    ggpubr::stat_pvalue_manual(
      bracket_df,
      label = "label",
      xmin = "group1",
      xmax = "group2",
      y.position = "y.position",
      tip.length = 0.01,
      bracket.size = 0.4,
      size = 3
    ) +
    coord_cartesian(ylim = c(min(df$lrm, na.rm = TRUE), y_top), clip = "off")
}

ggsave(out_path, plot = plt, width = 13, height = 8, dpi = 300)

used_pairs_out <- sub("(\\.[A-Za-z0-9]+)$", "_brackets_used.csv", out_path)
readr::write_csv(bracket_df, used_pairs_out)

message("Saved plot: ", out_path)
message("Saved bracket table: ", used_pairs_out)

