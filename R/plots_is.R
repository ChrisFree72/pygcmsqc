# R/plots_is.R
#
# Functions for visualizing internal standard (IS) signal intensity across
# batches and within individual batches.
#
# Internal standards are co-injected reference compounds added at a fixed
# known amount to every sample. Their signal intensity should remain
# consistent across all replicates and batches if instrument performance
# is stable. Significant drift or variability in IS signal indicates:
#   - Instrument sensitivity changes between injections
#   - Matrix suppression effects varying between samples
#   - Sample preparation inconsistencies
#
# Two complementary plot types are produced:
#   1. Cross-batch trend plot: mean IS intensity per batch with error bars,
#      useful for detecting systematic batch-to-batch instrument drift.
#   2. Per-batch replicate plot: individual IS intensities per replicate
#      within a single batch with CV annotation and ±1 SD bands, useful
#      for detecting within-batch outliers and injection order effects.
#
# Both plots use Area_BG_Sub (background-subtracted raw area) rather than
# Normalized_Area_BG_Sub because the IS itself is the normalization reference
# and cannot be self-normalized.
#
# Output subfolder: internal_standard/
#
# Contents:
#   Exported pipeline functions:
#     plot_is_across_batches()  — cross-batch trend plot
#     plot_is_per_batch()       — per-batch replicate-level plots


# ── plot_is_across_batches ────────────────────────────────────────────────────
#
#' Plot internal standard intensity trend across all batches
#'
#' Computes the mean and standard deviation of IS signal intensity within
#' each batch, then plots a connected point-and-error-bar chart showing how
#' IS intensity varies across the full run sequence. A consistent flat trend
#' indicates stable instrument performance; a declining or rising trend
#' suggests instrument drift that may require normalization or batch
#' correction.
#'
#' @param all_batches_subtracted A data frame as returned by
#'   \code{calculate_concentrations()}. Must contain columns \code{Batch_ID},
#'   \code{Molecule_Prefix}, and \code{Area_BG_Sub}.
#' @param out_dir Character. Base results directory. The plot will be written
#'   to a \code{internal_standard/} subfolder within this directory.
#'   Default \code{"."}.
#' @param output_file Character. Filename for the output PDF.
#'   Default \code{"IS_Averages_Per_Batch.pdf"}.
#' @param width  Numeric. PDF page width in inches. Default \code{8}.
#' @param height Numeric. PDF page height in inches. Default \code{6}.
#'
#' @return Invisibly returns \code{NULL}. Called for its side effect of
#'   writing a PDF file.
#'
#' @details
#' \strong{IS identification:} Rows are filtered to \code{Molecule_Prefix == "IS"}.
#' Ensure your IS molecule is named with the prefix "IS" in Skyline (e.g.,
#' "IS_1", "IS_deuterated") for it to be captured correctly.
#'
#' \strong{Error bars:} Represent ±1 SD of replicate IS intensities within
#' each batch. Wide error bars within a batch indicate within-batch injection
#' variability.
#'
#' \strong{What to modify:} The \code{out_dir}, \code{output_file},
#' \code{width}, and \code{height} arguments. To change the IS molecule
#' prefix from "IS", modify the filter inside this function.
#'
#' @examples
#' \dontrun{
#' plot_is_across_batches(all_data, out_dir = "results/")
#' }
#'
#' @export
plot_is_across_batches <- function(all_batches_subtracted,
                                   out_dir     = ".",
                                   output_file = "IS_Averages_Per_Batch.pdf",
                                   width       = 8,
                                   height      = 6) {

  # Create internal_standard subfolder if it doesn't exist
  plot_dir <- file.path(out_dir, "internal_standard")
  if (!dir.exists(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE)
    message("Created output subfolder: ", plot_dir)
  }

  # ── Filter to IS rows and summarize per batch ──────────────────────────────
  #
  # IS signal is summarized by batch rather than replicate to show the
  # overall batch-level trend. Per-replicate variation is shown separately
  # in plot_is_per_batch().
  is_data <- all_batches_subtracted %>%
    dplyr::filter(Molecule_Prefix == "IS") %>%
    dplyr::select(Batch_ID, Replicate_Name, Molecule_Prefix, Area_BG_Sub)

  if (nrow(is_data) == 0) {
    warning("No IS replicates found (Molecule_Prefix == 'IS'). ",
            "Skipping IS cross-batch plot. Check that your IS molecule ",
            "has prefix 'IS' in Skyline.")
    return(invisible(NULL))
  }

  # Compute mean and SD of IS intensity per batch in a single summarise call
  is_summary <- is_data %>%
    dplyr::group_by(Batch_ID) %>%
    dplyr::summarise(
      Avg_Area = mean(Area_BG_Sub, na.rm = TRUE),
      Std_Area = sd(Area_BG_Sub,   na.rm = TRUE),
      .groups  = "drop"
    )

  # ── Build plot ─────────────────────────────────────────────────────────────
  #
  # geom_line() connects batch means in the order they appear on the x-axis,
  # showing the directional trend across the run sequence.
  # geom_errorbar() shows ±1 SD of within-batch IS variability.
  p <- ggplot2::ggplot(
    is_summary,
    ggplot2::aes(x = Batch_ID, y = Avg_Area, fill = Batch_ID)
  ) +
    ggplot2::geom_line(
      ggplot2::aes(group = 1),
      color     = "red",
      linewidth = 1.1
    ) +
    ggplot2::geom_point(
      stat  = "identity",
      color = "black",
      size  = 3
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = Avg_Area - Std_Area,
        ymax = Avg_Area + Std_Area
      ),
      width     = 0.1,
      linewidth = 1,
      color     = "black"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = "Internal Standard Intensity Across Batches",
      x     = "Batch ID",
      y     = "Average Intensity (Area, BG Subtracted)"
    ) +
    ggplot2::scale_fill_viridis_d(option = "B") +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line.x      = ggplot2::element_line(linewidth = 1.1, color = "black"),
      axis.line.y      = ggplot2::element_line(linewidth = 1.1, color = "black"),
      panel.border     = ggplot2::element_blank(),
      axis.title       = ggplot2::element_text(face = "bold"),
      plot.title       = ggplot2::element_text(face = "bold"),
      axis.text        = ggplot2::element_text(face = "bold", color = "black"),
      legend.position  = "none",
      axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1, size = 9)
    )

  # ── Write PDF ──────────────────────────────────────────────────────────────
  out_path <- file.path(plot_dir, output_file)
  grDevices::pdf(out_path, width = width, height = height)
  print(p)
  grDevices::dev.off()

  message("Written: ", out_path)
  invisible(NULL)
}


# ── plot_is_per_batch ─────────────────────────────────────────────────────────
#
#' Plot IS intensity for every replicate within each batch, by sample class
#'
#' Produces a multi-page PDF. For each batch there is:
#' \enumerate{
#'   \item An \strong{All samples} page: every replicate, colored by
#'         \code{Replicate_Type} and grouped by class on the x-axis. The
#'         acceptance window is built around the \emph{Standards'} IS mean, so
#'         a matrix that suppresses or enhances IS (e.g. blood Unknowns) shows
#'         up as a shift away from the window. Long-dashed colored lines mark
#'         each class's own mean for a direct comparison.
#'   \item One page per class (Standard, QC, Unknown, Blank, Cup_Blank, as
#'         present), each judged against its own class mean so one class's
#'         level does not bias another's evaluation.
#' }
#'
#' Classes come from \code{Replicate_Type} in the \code{Batch_Info} sheet.
#'
#' @param all_batches_subtracted A data frame as returned by
#'   \code{calculate_concentrations()}. Must contain columns \code{Batch_ID},
#'   \code{Replicate_Name}, \code{Replicate_Type}, \code{Molecule_Prefix}, and
#'   \code{Area_BG_Sub}.
#' @param out_dir Character. Base results directory. The plot will be written
#'   to a \code{internal_standard/} subfolder within this directory.
#'   Default \code{"."}.
#' @param output_file Character. Filename for the output PDF.
#'   Default \code{"IS_Batch_Plots.pdf"}.
#' @param tolerance Numeric \code{c(lower, upper)} percent window around the
#'   reference mean. Default \code{c(-50, 100)} (50\%--200\% of the
#'   reference, as in EPA 8270-style internal standard area criteria).
#'   A single number \code{t} means \code{c(-t, t)}.
#' @param classes Character vector of \code{Replicate_Type} values that get
#'   their own page, in page order. Default all five classes.
#' @param width  Numeric. PDF page width in inches. Default \code{11}.
#' @param height Numeric. PDF page height in inches. Default \code{7}.
#'
#' @return Invisibly returns \code{NULL}. Called for its side effect of
#'   writing a multi-page PDF file.
#'
#' @details
#' \strong{Why a percent window:} a \eqn{\pm}SD band is relative to the data's
#' own spread, so it flags about a third of points (at 1 SD) no matter how
#' tight the data are. A percent-of-mean window flags only meaningful
#' deviations. The group mean \eqn{\pm}2 SD and \eqn{\pm}3 SD
#' (Levey-Jennings warning/action limits) are still drawn as thin grey
#' reference lines. Points outside the window get a red outline.
#'
#' \strong{Reference for the All samples page:} the mean IS of the
#' Standards in that batch (ICH M10 practice). If a batch has no Standards,
#' the mean of all replicates is used and the subtitle says so.
#'
#' \strong{Negative values} (below blank) are drawn at zero. Statistics use
#' the actual values. Mean, SD and window limits are shown in scientific
#' notation; CV is shown in percent.
#'
#' \strong{What to modify:} \code{tolerance} (from your lab SOP) and
#' \code{classes}.
#'
#' @examples
#' \dontrun{
#' plot_is_per_batch(all_data, out_dir = "results/", tolerance = c(-50, 100))
#' }
#'
#' @export
plot_is_per_batch <- function(all_batches_subtracted,
                              out_dir     = ".",
                              output_file = "IS_Batch_Plots.pdf",
                              tolerance   = c(-50, 100),
                              classes     = c("Standard", "QC", "Unknown",
                                              "Blank", "Cup_Blank"),
                              width       = 11,
                              height      = 7) {

  tolerance <- .check_tolerance(tolerance, "tolerance")

  # Create internal_standard subfolder if it doesn't exist
  plot_dir <- file.path(out_dir, "internal_standard")
  if (!dir.exists(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE)
    message("Created output subfolder: ", plot_dir)
  }

  # ── Filter to IS rows ──────────────────────────────────────────────────────
  if (!"Replicate_Type" %in% names(all_batches_subtracted)) {
    all_batches_subtracted$Replicate_Type <- NA_character_
  }
  class_colors <- c(.replicate_class_map(), "Unassigned" = "white")

  is_data <- all_batches_subtracted %>%
    dplyr::filter(.is_internal_standard(Molecule_Prefix),
                  is.finite(Area_BG_Sub)) %>%
    dplyr::mutate(
      Replicate_Type = .canon_replicate_type(Replicate_Type, warn = FALSE),
      Replicate_Type = dplyr::coalesce(Replicate_Type, "Unassigned")
    ) %>%
    dplyr::select(Batch_ID, Replicate_Name, Replicate_Type, Area_BG_Sub)

  if (nrow(is_data) == 0) {
    warning("No IS replicates found (Molecule_Prefix == 'IS'). ",
            "Skipping IS per-batch plots.")
    return(invisible(NULL))
  }

  class_order <- c(names(.replicate_class_map()), "Unassigned")
  batch_list  <- sort(unique(is_data$Batch_ID))
  n_pages     <- 0

  out_path <- file.path(plot_dir, output_file)
  grDevices::pdf(out_path, width = width, height = height)
  on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)

  for (batch in batch_list) {

    batch_data <- is_data %>%
      dplyr::filter(Batch_ID == batch) %>%
      dplyr::mutate(Replicate_Type = factor(Replicate_Type, levels = class_order))

    # x-axis: grouped by class, natural order of names within each class
    x_levels <- unlist(lapply(class_order, function(cl) {
      .natural_order(batch_data$Replicate_Name[batch_data$Replicate_Type == cl])
    }))

    class_means <- batch_data %>%
      dplyr::group_by(class = as.character(Replicate_Type)) %>%
      dplyr::summarise(mean = mean(Area_BG_Sub), .groups = "drop")

    std_mean <- class_means$mean[class_means$class == "Standard"]
    if (length(std_mean) == 1 && is.finite(std_mean) && std_mean > 0) {
      ref_mean <- std_mean; ref_label <- "Standards' IS mean"
    } else {
      ref_mean <- mean(batch_data$Area_BG_Sub); ref_label <- "all-sample mean (no Standards)"
    }

    # ── Page 1: all samples together ─────────────────────────────────────────
    print(.tolerance_band_plot(
      batch_data, fill_col = "Replicate_Type", fill_values = class_colors,
      ref_mean = ref_mean, ref_label = ref_label, tolerance = tolerance,
      title = paste0("Internal Standard — Batch ", batch, " — All samples"),
      subtitle_lead = "All replicates  |  ",
      x_levels = x_levels, class_means = class_means, fill_label = "Class"
    ))
    n_pages <- n_pages + 1

    # ── Pages 2+: one per class, each against its own mean ──────────────────
    for (cl in intersect(classes, as.character(unique(batch_data$Replicate_Type)))) {
      cl_data <- batch_data %>% dplyr::filter(Replicate_Type == cl)
      print(.tolerance_band_plot(
        cl_data, fill_col = "Replicate_Type", fill_values = class_colors,
        ref_mean = mean(cl_data$Area_BG_Sub), ref_label = paste0(cl, " mean"),
        tolerance = tolerance,
        title = paste0("Internal Standard — Batch ", batch, " — ", cl),
        subtitle_lead = paste0(cl, " (n = ", nrow(cl_data), ")  |  "),
        x_levels = .natural_order(cl_data$Replicate_Name), fill_label = "Class"
      ))
      n_pages <- n_pages + 1
    }
  }

  message("Written: ", out_path, " (", n_pages, " page(s))")
  invisible(NULL)
}
