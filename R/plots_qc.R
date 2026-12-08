# R/plots_qc.R
#
# Functions for visualizing Quality Control (QC) replicate signal intensity
# across batches and within individual batches.
#
# QC replicates are prepared reference materials injected alongside unknown
# samples at regular intervals throughout a batch sequence. Their signal
# should remain consistent across injections and batches if the analytical
# method is under control. Significant drift or variability in QC signal
# indicates method performance issues that may affect sample quantification.
#
# Four complementary plot types are produced:
#   1. Cross-batch trend (per analyte): mean QC intensity per batch with
#      error bars — detects systematic batch-to-batch drift per polymer.
#   2. Replicate-level scatter (per analyte): individual QC intensities
#      across all replicates and batches with ±SD bands — detects outliers
#      and between-batch variability at the replicate level.
#   3. All-batches bar chart: mean QC intensity per analyte pooled across
#      all batches — gives a single-page overview of relative polymer
#      response magnitudes.
#   4. Per-batch bar charts: mean QC intensity per analyte within each
#      batch — allows batch-specific QC review.
#
# All plots use Area_BG_Sub (background-subtracted raw signal).
#
# Output subfolder: qc_plots/
#
# Contents:
#   Internal helpers (not exported):
#     .qc_bar_theme()    — shared ggplot2 theme (defined in utils.R)
#     .qc_cleanup()      — shared filter/coerce step (defined in utils.R)
#
#   Exported pipeline functions:
#     plot_qc_across_batches()    — cross-batch trend per analyte
#     plot_qc_replicate_level()   — replicate-level scatter per analyte
#     plot_qc_bar_all_batches()   — all-batches summary bar chart
#     plot_qc_bar_by_batch()      — per-batch bar charts


# ── plot_qc_across_batches ────────────────────────────────────────────────────
#
#' Plot mean QC intensity trend across batches, one page per analyte
#'
#' For each analyte (Molecule_Prefix), computes the mean and SD of QC
#' replicate intensity within each batch and plots a connected
#' point-and-error-bar chart showing how QC intensity varies across the
#' batch sequence. Produces a multi-page PDF with one page per analyte.
#'
#' @param all_batches_subtracted A data frame as returned by
#'   \code{calculate_concentrations()}. Must contain \code{Batch_ID},
#'   \code{Replicate_Name}, \code{Replicate_Type}, \code{Molecule_Prefix},
#'   and \code{Area_BG_Sub}.
#' @param out_dir Character. Base results directory. Output goes to the
#'   \code{qc_plots/} subfolder. Default \code{"."}.
#' @param output_file Character. PDF filename.
#'   Default \code{"QC_Averages_Per_Batch.pdf"}.
#' @param width  Numeric. PDF width in inches. Default \code{8}.
#' @param height Numeric. PDF height in inches. Default \code{6}.
#'
#' @return Invisibly returns \code{NULL}. Called for its side effect of
#'   writing a PDF.
#'
#' @details
#' \strong{What to modify:} \code{out_dir}, \code{output_file},
#' \code{width}, \code{height}. Plot styling is controlled by
#' \code{.qc_bar_theme()} in \code{utils.R}.
#'
#' @examples
#' \dontrun{
#' plot_qc_across_batches(all_data, out_dir = "results/")
#' }
#'
#' @export
plot_qc_across_batches <- function(all_batches_subtracted,
                                   out_dir     = ".",
                                   output_file = "QC_Averages_Per_Batch.pdf",
                                   width       = 8,
                                   height      = 6) {

  # Create qc_plots subfolder automatically if it doesn't exist
  plot_dir <- file.path(out_dir, "qc_plots")
  if (!dir.exists(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE)
    message("Created output subfolder: ", plot_dir)
  }

  # ── Prepare data ───────────────────────────────────────────────────────────
  #
  # .qc_cleanup() (utils.R): filters to QC replicates, coerces column types,
  # and drops rows with missing or non-finite intensity values.
  data <- .qc_cleanup(all_batches_subtracted)

  if (nrow(data) == 0) {
    warning("No QC replicates found after filtering. ",
            "Skipping QC cross-batch plot.")
    return(invisible(NULL))
  }

  # Summarize QC intensity per Batch_ID × Molecule_Prefix.
  # Deduplication with distinct() guards against any residual duplicate rows
  # that could inflate means or produce multiple lines per analyte.
  qc_summary <- data %>%
    dplyr::group_by(Batch_ID, Molecule_Prefix) %>%
    dplyr::summarise(
      Avg_Area = mean(Area_BG_Sub, na.rm = TRUE),
      Std_Area = sd(Area_BG_Sub,   na.rm = TRUE),
      .groups  = "drop"
    ) %>%
    dplyr::distinct(Batch_ID, Molecule_Prefix, .keep_all = TRUE) %>%
    dplyr::mutate(
      # Replace NA/NaN (from single-replicate groups) with 0
      dplyr::across(where(is.numeric), ~ ifelse(is.na(.) | is.nan(.), 0, .)),
      # Plotted values are floored at 0: a negative background-subtracted
      # signal means "below blank" and is shown at zero. Stats are unchanged.
      Plot_Avg = pmax(Avg_Area, 0),
      Plot_Lo  = pmax(Avg_Area - Std_Area, 0),
      Plot_Hi  = pmax(Avg_Area + Std_Area, 0)
    )

  # ── Build one plot per analyte ─────────────────────────────────────────────
  out_path <- file.path(plot_dir, output_file)
  grDevices::pdf(out_path, width = width, height = height)
  on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)

  for (mp in unique(qc_summary$Molecule_Prefix)) {

    dsub <- qc_summary %>%
      dplyr::filter(Molecule_Prefix == mp) %>%
      dplyr::arrange(Batch_ID)  # connect points in batch order

    p <- ggplot2::ggplot(dsub, ggplot2::aes(x = Batch_ID, y = Plot_Avg)) +
      ggplot2::geom_line(
        ggplot2::aes(group = 1),
        color = "red", linewidth = 1.1
      ) +
      ggplot2::geom_point(shape = 21, fill = "black", size = 3) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = Plot_Lo, ymax = Plot_Hi),
        width = 0.1, linewidth = 1, color = "black"
      ) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::labs(
        title = paste0("QC Analyte Intensity Across Batches \u2014 ", mp),
        x     = "Batch ID",
        y     = "Average Intensity (Area, BG Subtracted)"
      ) +
      ggplot2::scale_y_continuous(expand = c(0, 0)) +
      ggplot2::theme(
        panel.grid.major = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        axis.line.x      = ggplot2::element_line(linewidth = 1.1, color = "black"),
        axis.line.y      = ggplot2::element_line(linewidth = 1.1, color = "black"),
        panel.border     = ggplot2::element_blank(),
        axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1, size = 9),
        axis.title       = ggplot2::element_text(face = "bold"),
        plot.title       = ggplot2::element_text(face = "bold"),
        axis.text        = ggplot2::element_text(face = "bold", color = "black")
      )

    print(p)
  }

  message("Written: ", out_path,
          " (", dplyr::n_distinct(qc_summary$Molecule_Prefix), " page(s))")
  invisible(NULL)
}


# ── plot_qc_replicate_level ───────────────────────────────────────────────────
#
#' Plot QC intensity at the replicate level across all batches, per analyte
#'
#' For each analyte, plots every individual QC replicate intensity across all
#' batches, colored by Batch_ID and grouped by batch on the x-axis. Each
#' replicate is judged against a percent acceptance window around the pooled
#' QC mean for that analyte (green = inside, red outline = outside). The
#' pooled mean \eqn{\pm}2 SD and \eqn{\pm}3 SD are drawn as thin grey
#' reference lines, and the subtitle reports mean, SD (scientific notation)
#' and CV\%.
#'
#' Produces a multi-page PDF with one page per analyte.
#'
#' @param all_batches_subtracted A data frame as returned by
#'   \code{calculate_concentrations()}.
#' @param out_dir Character. Base results directory. Output goes to the
#'   \code{qc_plots/} subfolder. Default \code{"."}.
#' @param output_file Character. PDF filename.
#'   Default \code{"QC_Replicate_Plots_Per_Analyte.pdf"}.
#' @param tolerance Numeric \code{c(lower, upper)} percent window around the
#'   pooled QC mean. Default \code{c(-50, 50)}, wide enough for unnormalized signal. A single number \code{t}
#'   means \code{c(-t, t)}.
#' @param sd_multiplier Deprecated and ignored; the acceptance band is now
#'   set by \code{tolerance}. Kept so older config scripts still run.
#' @param batch_order Character vector. Optional custom ordering of Batch_IDs
#'   for the x-axis grouping and legend. Default \code{NULL} sorts Batch_IDs.
#' @param width  Numeric. PDF width in inches. Default \code{11}.
#' @param height Numeric. PDF height in inches. Default \code{7}.
#'
#' @return Invisibly returns \code{NULL}. Called for its side effect of
#'   writing a PDF.
#'
#' @details
#' \strong{Why a percent window:} a \eqn{\pm}SD band is relative to the
#' data's own spread, so tighter QC data get a narrower band and roughly the
#' same share of points is flagged regardless of how good the data are.
#' A percent-of-mean window flags only meaningful deviations.
#'
#' \strong{Reference mean:} pooled across all batches for the analyte, so
#' batches that run systematically high or low stand out.
#'
#' \strong{Negative values} (below blank) are drawn at zero; statistics use
#' the actual values.
#'
#' \strong{What to modify:} \code{tolerance} (from your lab SOP) and
#' \code{batch_order}.
#'
#' @examples
#' \dontrun{
#' plot_qc_replicate_level(all_data, out_dir = "results/", tolerance = 50)
#' }
#'
#' @export
plot_qc_replicate_level <- function(all_batches_subtracted,
                                    out_dir       = ".",
                                    output_file   = "QC_Replicate_Plots_Per_Analyte.pdf",
                                    tolerance     = c(-50, 50),
                                    sd_multiplier = NULL,
                                    batch_order   = NULL,
                                    width         = 11,
                                    height        = 7) {

  if (!is.null(sd_multiplier)) {
    warning("plot_qc_replicate_level(): 'sd_multiplier' is no longer used. ",
            "The acceptance band is set by 'tolerance' (percent of the QC ",
            "mean); +/-2 SD and +/-3 SD are drawn as reference lines.",
            call. = FALSE)
  }
  tolerance <- .check_tolerance(tolerance, "tolerance")

  # Create qc_plots subfolder automatically if it doesn't exist
  plot_dir <- file.path(out_dir, "qc_plots")
  if (!dir.exists(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE)
    message("Created output subfolder: ", plot_dir)
  }

  # .qc_cleanup() filters to QC, drops IS, coerces types, drops non-finite rows
  data <- .qc_cleanup(all_batches_subtracted)

  if (nrow(data) == 0) {
    warning("No QC replicates found after filtering. ",
            "Skipping QC replicate-level plot.")
    return(invisible(NULL))
  }

  if (is.null(batch_order)) batch_order <- sort(unique(data$Batch_ID))
  batch_order <- c(batch_order, setdiff(unique(data$Batch_ID), batch_order))
  data$Batch_ID <- factor(data$Batch_ID, levels = batch_order)

  # Remove existing file to avoid device-lock issues on Windows
  out_path <- file.path(plot_dir, output_file)
  if (file.exists(out_path)) {
    try(suppressWarnings(file.remove(out_path)), silent = TRUE)
  }

  grDevices::pdf(out_path, width = width, height = height)
  on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)

  analytes <- sort(unique(data$Molecule_Prefix))
  for (mp in analytes) {

    dsub <- data %>% dplyr::filter(Molecule_Prefix == mp)
    if (nrow(dsub) == 0) next

    # x-axis grouped by batch, natural replicate order within each batch
    x_levels <- unlist(lapply(batch_order, function(b) {
      .natural_order(dsub$Replicate_Name[dsub$Batch_ID == b])
    }))

    print(.tolerance_band_plot(
      dsub, fill_col = "Batch_ID", fill_values = NULL,
      ref_mean  = mean(dsub$Area_BG_Sub),
      ref_label = "pooled QC mean",
      tolerance = tolerance,
      title     = paste0("QC Intensity (Replicate Level) — ", mp),
      subtitle_lead = paste0("All batches (n = ", nrow(dsub), ")  |  "),
      x_levels  = x_levels, fill_label = "Batch ID"
    ))
  }

  message("Written: ", out_path, " (", length(analytes), " page(s))")
  invisible(NULL)
}


# ── plot_qc_bar_all_batches ───────────────────────────────────────────────────
#
#' Bar chart of mean QC intensity per analyte pooled across all batches
#'
#' Produces a single-page bar chart showing the mean QC replicate intensity
#' for each analyte (Molecule_Prefix), pooled across all batches. Error bars
#' represent ±1 SD of individual replicate intensities. Useful for a rapid
#' overview of relative polymer signal magnitudes across the full project.
#'
#' @param all_batches_subtracted A data frame as returned by
#'   \code{calculate_concentrations()}.
#' @param out_dir Character. Base results directory. Output goes to the
#'   \code{qc_plots/} subfolder. Default \code{"."}.
#' @param output_file Character. PDF filename.
#'   Default \code{"QC_Bar_AllBatches.pdf"}.
#' @param sort_bars Character. Bar ordering: \code{"none"} (alphabetical),
#'   \code{"asc"} (ascending mean), or \code{"desc"} (descending mean).
#'   Default \code{"desc"}.
#' @param fill_palette Named character vector. Optional custom color palette
#'   mapping Molecule_Prefix values to hex colors. Default \code{NULL} uses
#'   viridis D.
#' @param width  Numeric. PDF width in inches. Default \code{11}.
#' @param height Numeric. PDF height in inches. Default \code{7}.
#'
#' @return Invisibly returns the ggplot object. Called primarily for its
#'   side effect of writing a PDF.
#'
#' @details
#' \strong{What to modify:} \code{sort_bars} to control bar ordering;
#' \code{fill_palette} to use custom polymer colors for publication figures.
#'
#' @examples
#' \dontrun{
#' plot_qc_bar_all_batches(
#'   all_data,
#'   out_dir   = "results/",
#'   sort_bars = "desc"
#' )
#' }
#'
#' @export
plot_qc_bar_all_batches <- function(all_batches_subtracted,
                                    out_dir      = ".",
                                    output_file  = "QC_Bar_AllBatches.pdf",
                                    sort_bars    = c("desc", "asc", "none"),
                                    fill_palette = NULL,
                                    width        = 11,
                                    height       = 7) {

  sort_bars <- match.arg(sort_bars)

  # Create qc_plots subfolder automatically if it doesn't exist
  plot_dir <- file.path(out_dir, "qc_plots")
  if (!dir.exists(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE)
    message("Created output subfolder: ", plot_dir)
  }

  data          <- .qc_cleanup(all_batches_subtracted)
  prefix_levels <- sort(unique(data$Molecule_Prefix))

  # Summarize across ALL batches (replicate-level stats)
  dd <- data %>%
    dplyr::group_by(Molecule_Prefix) %>%
    dplyr::summarise(
      mean_val = mean(Area_BG_Sub, na.rm = TRUE),
      sd_val   = sd(Area_BG_Sub,   na.rm = TRUE),
      n        = dplyr::n(),
      .groups  = "drop"
    ) %>%
    dplyr::mutate(
      sd_val = ifelse(is.finite(sd_val), sd_val, 0),
      lower  = pmax(0, mean_val - sd_val),
      upper  = pmax(0, mean_val + sd_val),
      # Bar height floored at 0 (below-blank mean shown as zero, not dropped)
      plot_val = pmax(0, mean_val)
    )

  if (sort_bars == "asc")  dd <- dd %>% dplyr::arrange(mean_val)
  if (sort_bars == "desc") dd <- dd %>% dplyr::arrange(dplyr::desc(mean_val))
  if (sort_bars == "none") dd <- dd %>% dplyr::arrange(Molecule_Prefix)

  # Lock in factor levels in the sorted row order so ggplot draws bars in
  # that order. Colors stay tied to prefix_levels via the fill scale limits.
  dd$Molecule_Prefix <- factor(dd$Molecule_Prefix, levels = dd$Molecule_Prefix)

  y_top <- max(dd$upper, na.rm = TRUE)
  y_top <- if (is.finite(y_top) && y_top > 0) y_top * 1.05 else 1

  g <- ggplot2::ggplot(
    dd,
    ggplot2::aes(x = Molecule_Prefix, y = plot_val, fill = Molecule_Prefix)
  ) +
    ggplot2::geom_col(width = 1, color = "black", linewidth = 0.5) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lower, ymax = upper),
      width = 0.5, linewidth = 0.5
    ) +
    ggplot2::labs(
      title    = "QC Mean Intensity by Analyte (All Batches)",
      subtitle = stringr::str_wrap(
        "Bar = mean of replicate intensities across all batches; error bars = \u00b11 SD",
        width = 100
      ),
      x    = "Molecule Prefix",
      y    = "Average Intensity (Area, BG Subtracted)",
      fill = "Molecule Prefix"
    ) +
    .qc_bar_theme() +
    ggplot2::scale_y_continuous(
      limits = c(0, y_top),
      expand = ggplot2::expansion(mult = c(0, 0.02))
    ) +
    ggplot2::scale_x_discrete(
      expand = ggplot2::expansion(mult = c(0.05, 0.05))
    ) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::coord_cartesian(clip = "off")

  if (!is.null(fill_palette)) {
    g <- g + ggplot2::scale_fill_manual(
      values = fill_palette, limits = prefix_levels, drop = FALSE
    )
  } else {
    g <- g + ggplot2::scale_fill_viridis_d(
      option = "D", begin = 0.20, end = 0.90,
      limits = prefix_levels, drop = FALSE
    )
  }

  out_path <- file.path(plot_dir, output_file)
  ggplot2::ggsave(filename = out_path, plot = g, width = width, height = height)
  message("Written: ", out_path)
  invisible(g)
}


# ── plot_qc_bar_by_batch ──────────────────────────────────────────────────────
#
#' Bar charts of mean QC intensity per analyte, one page per batch
#'
#' Produces a multi-page PDF with one bar chart per batch. Each chart shows
#' the mean QC replicate intensity per analyte within that batch, with ±1 SD
#' error bars. Analyte colors are consistent across all batch pages to allow
#' easy visual comparison.
#'
#' @param all_batches_subtracted A data frame as returned by
#'   \code{calculate_concentrations()}.
#' @param out_dir Character. Base results directory. Output goes to the
#'   \code{qc_plots/} subfolder. Default \code{"."}.
#' @param output_file Character. PDF filename.
#'   Default \code{"QC_Bar_ByBatch.pdf"}.
#' @param sort_bars Character. Bar ordering within each batch page:
#'   \code{"none"}, \code{"asc"}, or \code{"desc"}. Default \code{"desc"}.
#' @param fill_palette Named character vector. Optional custom color palette.
#'   Default \code{NULL} uses viridis D.
#' @param width  Numeric. PDF width in inches. Default \code{11}.
#' @param height Numeric. PDF height in inches. Default \code{7}.
#'
#' @return Invisibly returns \code{NULL}. Called for its side effect of
#'   writing a multi-page PDF.
#'
#' @details
#' \strong{Consistent colors:} Analyte fill colors are assigned from the
#' global set of all Molecule_Prefix values across the full dataset, not
#' just those present in each batch. This ensures colors are consistent
#' across batch pages even if some analytes are absent in certain batches.
#'
#' \strong{What to modify:} \code{sort_bars} and \code{fill_palette}.
#'
#' @examples
#' \dontrun{
#' plot_qc_bar_by_batch(
#'   all_data,
#'   out_dir   = "results/",
#'   sort_bars = "desc"
#' )
#' }
#'
#' @export
plot_qc_bar_by_batch <- function(all_batches_subtracted,
                                 out_dir      = ".",
                                 output_file  = "QC_Bar_ByBatch.pdf",
                                 sort_bars    = c("desc", "asc", "none"),
                                 fill_palette = NULL,
                                 width        = 11,
                                 height       = 7) {

  sort_bars <- match.arg(sort_bars)

  # Create qc_plots subfolder automatically if it doesn't exist
  plot_dir <- file.path(out_dir, "qc_plots")
  if (!dir.exists(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE)
    message("Created output subfolder: ", plot_dir)
  }

  data          <- .qc_cleanup(all_batches_subtracted)
  prefix_levels <- sort(unique(data$Molecule_Prefix))

  # Summarize within each batch
  dd <- data %>%
    dplyr::group_by(Batch_ID, Molecule_Prefix) %>%
    dplyr::summarise(
      mean_val = mean(Area_BG_Sub, na.rm = TRUE),
      sd_val   = sd(Area_BG_Sub,   na.rm = TRUE),
      n        = dplyr::n(),
      .groups  = "drop"
    ) %>%
    dplyr::mutate(
      sd_val = ifelse(is.finite(sd_val), sd_val, 0),
      lower  = pmax(0, mean_val - sd_val),
      upper  = pmax(0, mean_val + sd_val),
      # Bar height floored at 0 (below-blank mean shown as zero, not dropped)
      plot_val = pmax(0, mean_val)
    )

  batches <- unique(dd$Batch_ID)
  if (length(batches) == 0) {
    warning("No QC batches found. Skipping per-batch QC bar plot.")
    return(invisible(NULL))
  }

  out_path <- file.path(plot_dir, output_file)
  grDevices::pdf(out_path, width = width, height = height)
  on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)

  for (b in batches) {
    sub <- dd %>% dplyr::filter(Batch_ID == b)

    if (sort_bars == "asc")  sub <- sub %>% dplyr::arrange(mean_val)
    if (sort_bars == "desc") sub <- sub %>% dplyr::arrange(dplyr::desc(mean_val))
    if (sort_bars == "none") sub <- sub %>% dplyr::arrange(Molecule_Prefix)

    # Bar order follows the sort above; colors stay consistent across batch
    # pages because the fill scale limits use the global prefix_levels.
    sub$Molecule_Prefix <- factor(sub$Molecule_Prefix, levels = sub$Molecule_Prefix)

    y_top <- max(sub$upper, na.rm = TRUE)
    y_top <- if (is.finite(y_top) && y_top > 0) y_top * 1.05 else 1

    g <- ggplot2::ggplot(
      sub,
      ggplot2::aes(x = Molecule_Prefix, y = plot_val, fill = Molecule_Prefix)
    ) +
      ggplot2::geom_col(width = 1, color = "black", linewidth = 0.5) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = lower, ymax = upper),
        width = 0.5, linewidth = 0.5
      ) +
      ggplot2::labs(
        title    = paste0("QC Mean Intensity by Analyte \u2014 Batch ", b),
        subtitle = stringr::str_wrap(
          "Bar = mean of replicate intensities within this batch; error bars = \u00b11 SD",
          width = 100
        ),
        x    = "Molecule Prefix",
        y    = "Average Intensity (Area, BG Subtracted)",
        fill = "Molecule Prefix"
      ) +
      .qc_bar_theme() +
      ggplot2::scale_y_continuous(
        limits = c(0, y_top),
        expand = ggplot2::expansion(mult = c(0, 0.02))
      ) +
      ggplot2::scale_x_discrete(
        expand = ggplot2::expansion(mult = c(0.05, 0.05))
      ) +
      ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
      ggplot2::coord_cartesian(clip = "off")

    if (!is.null(fill_palette)) {
      g <- g + ggplot2::scale_fill_manual(
        values = fill_palette, limits = prefix_levels, drop = FALSE
      )
    } else {
      g <- g + ggplot2::scale_fill_viridis_d(
        option = "D", begin = 0.20, end = 0.90,
        limits = prefix_levels, drop = FALSE
      )
    }

    print(g)
  }

  message("Written: ", out_path,
          " (", length(batches), " page(s))")
  invisible(NULL)
}
