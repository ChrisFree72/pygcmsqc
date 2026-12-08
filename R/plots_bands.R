# R/plots_bands.R
#
# Shared internal helpers for the replicate-level IS and QC plots.
#
# Acceptance is judged against a fixed PERCENT window around a reference
# mean (e.g. -50% / +100% for IS, +/-30% for QC) rather than +/-1 SD of the
# data itself. An SD band always flags roughly a third of points no matter
# how tight the data are (tighter data -> narrower band -> same share
# flagged), so it measures spread relative to itself, not acceptability.
# The +/-2 SD and +/-3 SD lines (Levey-Jennings warning / action limits)
# are still drawn as thin reference lines for statistical context.
#
# Contents (all internal, not exported):
#   .sci()                  - compact scientific notation for subtitles
#   .replicate_class_map()  - fixed class order and colors
#   .natural_order()        - "Sample_2" before "Sample_10"
#   .check_tolerance()      - validates a c(lower, upper) percent window
#   .tolerance_band_plot()  - draws one replicate-level page


# -- .sci ---------------------------------------------------------------------
#
# Formats numbers as compact scientific notation, e.g. 1.85e+09.
#
#' @keywords internal
.sci <- function(x, digits = 2) {
  ifelse(is.finite(x), formatC(x, format = "e", digits = digits), "NA")
}


# -- .replicate_class_map -----------------------------------------------------
#
# Class order and colors, matching plots_calibration.R and
# plots_concentrations.R so a class looks the same in every PDF.
#
#' @keywords internal
.replicate_class_map <- function() {
  c(
    "Standard"  = "darkgray",
    "QC"        = "darkgreen",
    "Unknown"   = "maroon",
    "Blank"     = "blue",
    "Cup_Blank" = "orange"
  )
}


# -- .natural_order -----------------------------------------------------------
#
# Unique values in natural order, so numbered replicates sort as people
# expect ("Blood_Sample_2" before "Blood_Sample_10").
#
#' @keywords internal
.natural_order <- function(x) {
  x <- unique(as.character(x))
  x[stringr::str_order(x, numeric = TRUE)]
}


# -- .check_tolerance ---------------------------------------------------------
#
# A tolerance is c(lower_pct, upper_pct) relative to the reference mean,
# e.g. c(-50, 100) accepts 50% to 200% of the reference. A single number
# t is read as c(-t, t).
#
#' @keywords internal
.check_tolerance <- function(tol, arg = "tolerance") {
  if (length(tol) == 1) tol <- c(-abs(tol), abs(tol))
  if (length(tol) != 2 || !is.numeric(tol) || any(!is.finite(tol)) ||
      tol[1] > 0 || tol[2] < 0 || tol[1] <= -100) {
    stop(arg, " must be c(lower, upper) in percent with lower in (-100, 0] ",
         "and upper >= 0, e.g. c(-50, 100); or a single number such as 30.",
         call. = FALSE)
  }
  tol
}


# -- .tolerance_band_plot -----------------------------------------------------
#
# Draws one replicate-level page:
#   - green band  = reference mean x (1 + tolerance/100), the acceptance window
#   - red bands   = outside the window
#   - black dashed line = reference mean
#   - grey dotted / dot-dash lines = group mean +/-2 SD and +/-3 SD
#   - optional long-dashed colored lines = per-class means (matrix-effect cue)
#   - points filled by `fill_col`; points outside the window get a thick red
#     outline. Negative (below-blank) values are drawn at zero.
#
# @param df         Data frame with Replicate_Name, Area_BG_Sub and fill_col.
# @param fill_col   Column used for point fill (e.g. "Replicate_Type").
# @param fill_values Named color vector for fill_col (NULL = viridis).
# @param ref_mean   Reference mean the tolerance window is built around.
# @param ref_label  Text describing the reference, for the subtitle.
# @param tolerance  c(lower_pct, upper_pct).
# @param title      Plot title.
# @param subtitle_lead Text placed before the statistics in the subtitle.
# @param x_levels   Replicate_Name order for the x-axis.
# @param class_means Optional data frame (class, mean) for per-class lines.
# @return A ggplot object.
#
#' @keywords internal
.tolerance_band_plot <- function(df, fill_col, fill_values = NULL,
                                 ref_mean, ref_label, tolerance,
                                 title, subtitle_lead, x_levels,
                                 class_means = NULL, fill_label = NULL) {

  vals  <- df$Area_BG_Sub
  mu    <- mean(vals, na.rm = TRUE)
  sigma <- stats::sd(vals, na.rm = TRUE)
  if (!is.finite(sigma)) sigma <- 0
  cv    <- if (is.finite(mu) && mu != 0) sigma / abs(mu) * 100 else NA_real_

  has_window <- is.finite(ref_mean) && ref_mean > 0
  lo <- if (has_window) ref_mean * (1 + tolerance[1] / 100) else NA_real_
  hi <- if (has_window) ref_mean * (1 + tolerance[2] / 100) else NA_real_

  df <- df %>%
    dplyr::mutate(
      Replicate_Name = factor(Replicate_Name, levels = x_levels),
      Plot_Area      = pmax(Area_BG_Sub, 0),
      Flagged        = has_window & (Area_BG_Sub < lo | Area_BG_Sub > hi)
    )
  n_flag <- sum(df$Flagged, na.rm = TRUE)

  sd_lines <- data.frame(
    y    = c(mu - 3 * sigma, mu - 2 * sigma, mu + 2 * sigma, mu + 3 * sigma),
    type = c("±3 SD", "±2 SD", "±2 SD", "±3 SD")
  )
  sd_lines <- sd_lines[is.finite(sd_lines$y) & sd_lines$y > 0 & sigma > 0, ]

  top_y <- max(c(df$Plot_Area, hi, sd_lines$y, class_means$mean), na.rm = TRUE)
  top_y <- if (is.finite(top_y) && top_y > 0) top_y * 1.08 else 1
  n_x   <- length(x_levels)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Replicate_Name, y = Plot_Area))

  if (has_window) {
    p <- p +
      ggplot2::annotate("rect", xmin = 0.5, xmax = n_x + 0.5,
                        ymin = max(lo, 0), ymax = min(hi, top_y),
                        alpha = 0.18, fill = "green") +
      ggplot2::annotate("rect", xmin = 0.5, xmax = n_x + 0.5,
                        ymin = 0, ymax = max(lo, 0),
                        alpha = 0.18, fill = "red")
    if (hi < top_y) {
      p <- p + ggplot2::annotate("rect", xmin = 0.5, xmax = n_x + 0.5,
                                 ymin = hi, ymax = top_y,
                                 alpha = 0.18, fill = "red")
    }
    p <- p + ggplot2::geom_hline(yintercept = ref_mean, color = "black",
                                 linetype = "dashed", linewidth = 1)
  }

  if (nrow(sd_lines) > 0) {
    p <- p + ggplot2::geom_hline(
      data = sd_lines,
      ggplot2::aes(yintercept = y, linetype = type),
      color = "grey35", linewidth = 0.6
    ) +
      ggplot2::scale_linetype_manual(
        name   = paste0("Group mean ", "±"),
        values = c("±2 SD" = "dotted", "±3 SD" = "dotdash")
      )
  }

  if (!is.null(class_means) && nrow(class_means) > 0) {
    p <- p + ggplot2::geom_hline(
      data = class_means,
      ggplot2::aes(yintercept = pmax(mean, 0), color = class),
      linetype = "longdash", linewidth = 0.8, show.legend = FALSE
    )
    if (!is.null(fill_values)) {
      p <- p + ggplot2::scale_color_manual(values = fill_values, guide = "none")
    }
  }

  p <- p +
    # One layer; outline color/size set per point (not mapped), so points
    # outside the window get a thick red outline while legend keys stay plain.
    ggplot2::geom_point(
      ggplot2::aes(fill = .data[[fill_col]]),
      shape  = 21,
      color  = ifelse(df$Flagged, "red", "black"),
      size   = ifelse(df$Flagged, 3.6, 3),
      stroke = ifelse(df$Flagged, 1.6, 0.6)
    ) +
    ggplot2::scale_x_discrete(limits = x_levels) +
    ggplot2::guides(fill = ggplot2::guide_legend(
      override.aes = list(size = 3.5, color = "black", stroke = 0.6)
    ))

  p <- p + if (!is.null(fill_values)) {
    ggplot2::scale_fill_manual(values = fill_values, drop = TRUE,
                               name = fill_label %||% fill_col)
  } else {
    ggplot2::scale_fill_viridis_d(option = "B", name = fill_label %||% fill_col)
  }

  window_txt <- if (has_window) {
    paste0("Window = ", ref_label, " ", tolerance[1], "% / +", tolerance[2],
           "% (", .sci(lo), " to ", .sci(hi), ")  |  Outside (red outline): ", n_flag,
           " of ", sum(!is.na(vals)))
  } else {
    paste0("No acceptance window (", ref_label, " is not positive)")
  }

  p +
    ggplot2::labs(
      title    = title,
      subtitle = paste0(
        subtitle_lead,
        "Mean = ", .sci(mu), "  |  SD = ", .sci(sigma),
        "  |  CV = ", ifelse(is.finite(cv), sprintf("%.1f%%", cv), "NA"),
        "\n", window_txt
      ),
      x = "Replicate Name",
      y = "Intensity (Area, BG Subtracted)"
    ) +
    ggplot2::scale_y_continuous(limits = c(0, top_y), expand = c(0, 0),
                                labels = function(b) .sci(b, 1)) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border     = ggplot2::element_blank(),
      axis.line        = ggplot2::element_line(linewidth = 1.1, color = "black"),
      axis.title       = ggplot2::element_text(face = "bold"),
      plot.title       = ggplot2::element_text(face = "bold"),
      plot.subtitle    = ggplot2::element_text(face = "bold", size = 9.5),
      axis.text        = ggplot2::element_text(face = "bold", color = "black"),
      axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1, size = 7),
      legend.position  = "bottom",
      legend.title     = ggplot2::element_text(face = "bold"),
      plot.margin      = ggplot2::margin(10, 20, 10, 20)
    )
}


# -- %||% ---------------------------------------------------------------------
#' @keywords internal
`%||%` <- function(a, b) if (is.null(a)) b else a
