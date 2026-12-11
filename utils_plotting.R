# =============================================================================
# utils_plotting.R - Shared plotting functions and theme
# =============================================================================
# Input:  None
# Output: None
#
# Description: Defines the publication-ready ggplot theme, color palettes,
# and shared plotting utilities used throughout the analysis pipeline.
# =============================================================================


library(zoo)
library(ggplot2)
library(ggpubr)

# =============================================================================
# Gaussian kernel smoothing
# =============================================================================

#' Create a normalised Gaussian kernel.
#'
#' @param span Kernel width in samples (rounded to integer).
#' @return Numeric vector of kernel weights summing to 1.
make_gaussian_kernel <- function(span) {
  span <- round(span)
  t    <- seq(-span / 2, span / 2, length.out = span)
  sigma <- span / 6
  w    <- dnorm(t, sd = sigma)
  w / sum(w)
}

#' Apply Gaussian smoothing to a vector, handling NAs.
#'
#' Uses a rolling weighted average with a Gaussian kernel.
#' NA values are excluded from the weighted average (not propagated).
#'
#' @param x    Numeric vector to smooth.
#' @param span Kernel width in samples.
#' @return Smoothed numeric vector (same length as input).
smooth_na_gaussian <- function(x, span) {
  w <- make_gaussian_kernel(span)
  k <- length(w)

  zoo::rollapply(
    x,
    width   = k,
    align   = "center",
    partial = TRUE,
    FUN = function(v) {
      valid <- !is.na(v)
      if (!any(valid)) return(NA_real_)
      w_sub <- w[seq_along(v)][valid]
      sum(v[valid] * w_sub) / sum(w_sub)
    }
  )
}

# =============================================================================
# Colour palette and display labels
# =============================================================================

# Colours keyed to data-level factor names (underscores)
type_colors <- c(
  uncued_switch = "#E74C3C",   # red
  cued_switch = "#F4D03F",   # gold
  no_switch   = "#69b3a2"    # teal
)

# Title-case display labels for plots
type_labels <- c(
  uncued_switch = "Uncued\nswitch",
  cued_switch = "Cued\nswitch",
  no_switch   = "No\nswitch"
)

# =============================================================================
# Plotting functions
# =============================================================================

#' Bar plot of model-based estimated marginal means.
plot_bar <- function(emm_df, type_colors, y_label = "value",
                     lim = NULL) {
  ggplot() +
    geom_col(
      data = emm_df,
      aes(x = type, y = emmean, fill = type),
      color = "black", linewidth = 0.5, width = 0.7
    ) +
    geom_errorbar(
      data = emm_df,
      aes(x = type, ymin = emmean - SE, ymax = emmean + SE),
      width = 0, linewidth = 0.5, color = "black"
    ) +
    scale_fill_manual(values = type_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = lim) +
    scale_x_discrete(limits = c("uncued_switch", "cued_switch", "no_switch"), labels = type_labels) +
    labs(x = NULL, y = y_label) +
    theme_pubr(base_size = 8) +
    theme(legend.position = "none",
          axis.text.x = element_text(size = 8),
          axis.title  = element_text(size = 8),
          plot.margin = margin(t = 5, r = 5, b = 5, l = 5))
}

#' Identity (scatter) plot comparing two conditions at participant level.
plot_identity <- function(subj_means, x_type, y_type,
                          x_label = NULL, y_label = NULL, lim = NULL, add_centroid = FALSE) {
  df_wide <- subj_means %>%
    filter(type %in% c(x_type, y_type)) %>%
    select(PID, type, mean, n) %>%
    tidyr::pivot_wider(
      names_from  = type,
      values_from = c(mean, n),
      names_sep   = "___"
    )

  x_mean_col <- paste0("mean___", x_type)
  y_mean_col <- paste0("mean___", y_type)
  x_n_col    <- paste0("n___", x_type)
  y_n_col    <- paste0("n___", y_type)

  if (is.null(x_label)) x_label <- type_labels[x_type]
  if (is.null(y_label)) y_label <- type_labels[y_type]

  p <- ggplot(df_wide, aes(x = .data[[x_mean_col]], y = .data[[y_mean_col]])) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", color = "grey40") +
    geom_point(
      aes(size = .data[[x_n_col]] + .data[[y_n_col]]),
      alpha = 0.7, color = "grey40", shape = 16
    ) +
    scale_size_continuous(range = c(0.5, 3)) +
    coord_cartesian(xlim = lim, ylim = lim) +
    labs(x = x_label, y = y_label) +
    theme_pubr(base_size = 8) +
    theme(legend.position = "none",
          axis.text.x = element_text(size = 8),
          axis.title  = element_text(size = 8))
          
  if (add_centroid) {
    centroid_data <- data.frame(
      x_mean = mean(df_wide[[x_mean_col]], na.rm = TRUE),
      y_mean = mean(df_wide[[y_mean_col]], na.rm = TRUE),
      x_se   = sd(df_wide[[x_mean_col]], na.rm = TRUE) / sqrt(sum(!is.na(df_wide[[x_mean_col]]))),
      y_se   = sd(df_wide[[y_mean_col]], na.rm = TRUE) / sqrt(sum(!is.na(df_wide[[y_mean_col]])))
    )
    
    p <- p +
      geom_errorbar(data = centroid_data, aes(x = x_mean, y = y_mean, ymin = y_mean - y_se, ymax = y_mean + y_se), color = "black", width = 0, linewidth = 0.5) +
      geom_errorbarh(data = centroid_data, aes(x = x_mean, y = y_mean, xmin = x_mean - x_se, xmax = x_mean + x_se), color = "black", height = 0, linewidth = 0.5) +
      geom_point(data = centroid_data, aes(x = x_mean, y = y_mean), color = "black", size = 1)
  }
  
  p
}



#' Add significance bracket lines to a plot.
add_sig_lines <- function(base_plot, sig_df, y_position = NULL) {
  sig_df <- sig_df %>% filter(!is.na(label))
  if (nrow(sig_df) == 0) return(base_plot)

  sig_df$y.position <- y_position[seq_len(nrow(sig_df))]

  base_plot +
    geom_segment(
      data = sig_df,
      aes(x = x1, xend = x2, y = y.position, yend = y.position),
      color = "black", linewidth = 0.3
    ) +
    geom_text(
      data = sig_df,
      aes(x = (x1 + x2) / 2, y = y.position, label = label),
      vjust = 0, size = 2.5
    )
}

# =============================================================================
# Saving helpers
# =============================================================================

#' Save a ggplot object as both PNG and RDS.
save_figure <- function(plt, name, width, height, units = "cm",
                        bg = "white", fig_dir = "figs") {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(fig_dir, paste0(name, ".png")),
         plot = plt, width = width, height = height,
         units = units, bg = bg)
  saveRDS(plt, file.path(fig_dir, paste0(name, ".rds")))
  message("Figure saved: ", name)
}

