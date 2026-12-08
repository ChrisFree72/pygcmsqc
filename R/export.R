# R/export.R
#
# Functions for exporting pipeline results to styled Excel workbooks.
#
# Three workbooks are produced:
#
#   1. R2_Comparison.xlsx (export_r2_table):
#      One sheet containing the calibration model parameter table from
#      run_calibration() — R² values, slopes, intercepts, removed
#      calibrators, and improvement flags for every Batch_ID ×
#      Molecule_Prefix combination. Used to review and audit calibration
#      quality across batches.
#
#   2. Total_Batch_Info.xlsx (export_batch_info):
#      One sheet containing the full All_Batches_Subtracted data frame —
#      every row and column including raw signals, background-subtracted
#      signals, calibration metadata, calculated concentrations, and ug/g
#      values. This is the master output table for downstream analysis.
#
#   3. Final_Sample_Data_Output_Normalized.xlsx and
#      Final_Sample_Data_Output_Unnormalized.xlsx (export_wide_concentrations):
#      One workbook per signal type, each with three sheets sharing the same
#      rows (one per Unknown replicate):
#        ug_per_g / ug_per_mL - concentration, headers like "PE (ug/mL)"
#        Total_ug             - ug per sample (concentration x amount),
#                               headers like "PE (ug)", plus a final
#                               "Total Detected Polymers (ug)" column
#        Sample_Info          - sample weight (g) or volume (mL)
#      The sample amount also sits beside each sample name. Rows are banded
#      by Batch_ID. Negatives/NAs are reported as 0. Values are shown to 3
#      significant figures. This is the primary deliverable.
#
# All workbooks use consistent styling:
#   - Bold, gray-filled header row
#   - Frozen header row (scroll-safe)
#   - Auto-fitted column widths
#   - Batch-banded row colors (Final_Sample_Data_Output only)
#
# Output subfolder: All three files are written directly to out_dir
#   (no subfolder) since they are primary data deliverables, not
#   diagnostic plots.
#
# Contents:
#   Internal helpers (not exported):
#     build_wide()               — pivots Unknown ug/g to wide format
#     .make_light_palette()      — generates pastel batch band colors
#     .style_sheet_by_batch()    — applies header and batch band styles
#
#   Exported pipeline functions:
#     export_r2_table()           — writes R2_Comparison.xlsx
#     export_batch_info()         — writes Total_Batch_Info.xlsx
#     export_wide_concentrations() — writes Final_Sample_Data_Output.xlsx


# ══ Internal helpers ══════════════════════════════════════════════════════════

# ── build_wide ────────────────────────────────────────────────────────────────
#
# Pivots Unknown replicate ug/g concentration data from long to wide format.
# Each row is one replicate; each column is one analyte (Molecule_Prefix).
# Only Unknown replicates are included — Standards, QC, and Blanks are
# excluded from the reportable concentration table.
#
# Post-pivot processing:
#   - NA and negative values are replaced with 0 (below-blank or missing
#     measurements reported as non-detect)
#   - Values are rounded to 3 significant figures for reporting clarity
#   - Replicate_Type column is dropped (all rows are Unknown)
#   - Analyte columns are sorted alphabetically
#
# @param df       A data frame from calculate_concentrations().
# @param calc_col Character. Which concentration column to pivot.
#                 "Norm_ug_Per_Gram" or "Unnorm_ug_Per_Gram".
# @return A wide data frame with columns: Batch_ID, Replicate_Name,
#         then one column per Molecule_Prefix.
#
#' @keywords internal
build_wide <- function(df, calc_col, digits = 3) {

  # Filter to Unknown replicates only, and drop the internal standard: it is
  # the normalization reference, not a reportable analyte.
  df_unknown <- df %>%
    dplyr::filter(Replicate_Type == "Unknown",
                  !.is_internal_standard(Molecule_Prefix))

  if (nrow(df_unknown) == 0) {
    warning("No Unknown replicates found. Wide export will be empty.")
    return(data.frame())
  }

  # Prepare long form for pivoting.
  # Convert calc_col to character before pivoting to avoid type conflicts
  # when some batches have numeric and others have NA for the same analyte.
  combined_long <- df_unknown %>%
    dplyr::transmute(
      Batch_ID, Replicate_Name, Replicate_Type,
      Molecule_Prefix,
      value = as.character(.data[[calc_col]])
    )

  # Pivot wide: one column per Molecule_Prefix.
  # first_non_na() (utils.R) resolves any duplicate replicate/analyte pairs
  # without arbitrary aggregation — takes the first non-NA value encountered.
  wide <- combined_long %>%
    tidyr::pivot_wider(
      names_from  = Molecule_Prefix,
      values_from = value,
      values_fn   = list(value = first_non_na)
    ) %>%
    .arrange_replicates()

  # Column ordering: ID columns first, then analytes alphabetically
  id_cols  <- c("Batch_ID", "Replicate_Name", "Replicate_Type")
  mol_cols <- sort(setdiff(names(wide), id_cols))
  wide     <- wide[, c(id_cols, mol_cols)]

  # Post-pivot cleaning:
  #   1. Parse character back to numeric (pivot coerces to character)
  #   2. Replace NA and negative values with 0 (non-detect reporting)
  #   3. Round to 3 significant figures for reporting
  #   4. Drop Replicate_Type (all rows are Unknown, redundant in wide format)
  wide %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(mol_cols),
        ~ {
          x           <- suppressWarnings(as.numeric(.))
          x[is.na(x) | x < 0] <- 0
          x
        }
      )
    ) %>%
    dplyr::mutate(
      # digits = NULL keeps full precision (used when values feed further
      # calculations, e.g. total ug, and are rounded afterwards)
      dplyr::across(dplyr::all_of(mol_cols),
                    ~ if (is.null(digits)) .x else signif(.x, digits))
    ) %>%
    dplyr::select(-Replicate_Type)
}


# ── .arrange_replicates ───────────────────────────────────────────────────────
#
# Sorts rows by Batch_ID, then Replicate_Name in natural order, so
# "Blood_Sample_2" comes before "Blood_Sample_10". Shared by every sheet of
# Final_Sample_Data_Output.xlsx so their rows line up.
#
#' @keywords internal
.arrange_replicates <- function(df) {
  if (nrow(df) == 0) return(df)
  df[order(df$Batch_ID,
           stringr::str_rank(df$Replicate_Name, numeric = TRUE)), , drop = FALSE]
}


# ── .make_light_palette ───────────────────────────────────────────────────────
#
# Generates a vector of light pastel hex colors for batch row banding.
# Uses a predefined set of 10 distinctive pastels; for more than 10 batches,
# additional very-light HCL tints are generated programmatically.
#
# Excel does not support alpha transparency in cell fills, so pre-tinted
# light colors are used directly rather than applying alpha to base colors.
#
# @param n Integer. Number of distinct colors needed (one per batch).
# @return A character vector of n hex color codes.
#
#' @keywords internal
.make_light_palette <- function(n) {
  base <- c("#FDEBD0", "#D6EAF8", "#E8DAEF", "#D5F5E3", "#FADBD8",
            "#E5E7E9", "#FCF3CF", "#E8F8F5", "#F5EEF8", "#EBDEF0")
  if (n <= length(base)) {
    base[seq_len(n)]
  } else {
    # Generate additional very-light tints using HCL color space.
    # Low chroma (c = 20) and high luminance (l = 95) ensure all generated
    # colors are pale enough to not interfere with text readability.
    grDevices::hcl(h = seq(0, 1, length.out = n) * 360, c = 20, l = 95)
  }
}


# ── .style_sheet_by_batch ─────────────────────────────────────────────────────
#
# Applies consistent Excel styling to a worksheet:
#   - Bold, light gray (#BFBFBF) header row (row 1)
#   - Frozen header row so it stays visible while scrolling
#   - Light pastel row banding by Batch_ID (different color per batch block)
#   - Auto-fitted column widths for readability
#
# Row indices are offset by +1 to account for the header row occupying row 1
# in the Excel sheet (data rows start at row 2).
#
# @param wb    An openxlsx workbook object.
# @param sheet Character. Sheet name to style.
# @param df    The data frame written to this sheet (used to compute row
#              ranges per Batch_ID).
# @return Invisibly returns NULL. Called for its side effects on wb.
#
#' @keywords internal
.style_sheet_by_batch <- function(wb, sheet, df) {
  n_rows <- nrow(df)
  n_cols <- ncol(df)

  if (n_rows == 0 || n_cols == 0) {
    message("Sheet '", sheet, "': no rows or columns to style.")
    return(invisible(NULL))
  }

  # ── Header row: bold text, light gray fill ─────────────────────────────────
  header_style <- openxlsx::createStyle(
    textDecoration = "bold",
    fgFill         = "#BFBFBF"
  )
  openxlsx::addStyle(
    wb, sheet = sheet, style = header_style,
    rows = 1, cols = 1:n_cols, gridExpand = TRUE
  )

  # Freeze the header row so column names stay visible when scrolling down
  openxlsx::freezePane(wb, sheet = sheet, firstRow = TRUE)

  # ── Batch row banding ──────────────────────────────────────────────────────
  #
  # Add a row_idx column (+1 offset for header) to map each data row to its
  # Excel row number, then group by Batch_ID to get contiguous row ranges.
  batches_df   <- df %>% dplyr::mutate(row_idx = dplyr::row_number() + 1)
  uniq_batches <- unique(batches_df$Batch_ID)
  pal          <- .make_light_palette(length(uniq_batches))

  # Create one style object per batch and name them by Batch_ID
  batch_styles <- lapply(pal, function(col) {
    openxlsx::createStyle(fgFill = col)
  })
  names(batch_styles) <- as.character(uniq_batches)

  # Apply each batch's style to its rows.
  # stack = TRUE preserves the bold header style applied above.
  for (b in uniq_batches) {
    rows_b <- batches_df %>%
      dplyr::filter(Batch_ID == b) %>%
      dplyr::pull(row_idx)

    if (length(rows_b) > 0) {
      openxlsx::addStyle(
        wb, sheet = sheet,
        style     = batch_styles[[as.character(b)]],
        rows      = rows_b, cols = 1:n_cols,
        gridExpand = TRUE, stack = TRUE
      )
    }
  }

  # Auto-fit column widths based on content
  openxlsx::setColWidths(wb, sheet = sheet,
                         cols = 1:n_cols, widths = "auto")

  message("  Sheet '", sheet, "': styled ", length(uniq_batches),
          " batch group(s).")
  invisible(NULL)
}


# ══ Exported pipeline functions ═══════════════════════════════════════════════

# ── export_r2_table ───────────────────────────────────────────────────────────
#
#' Export calibration R² comparison table to Excel
#'
#' Writes the calibration model parameter table from \code{run_calibration()}
#' to a single-sheet Excel workbook with a bold, gray header row and
#' auto-fitted column widths. Used to audit calibration quality and review
#' which calibrators were removed by the optimizer for each batch and analyte.
#'
#' @param model_params A data frame as returned by \code{run_calibration()}.
#' @param out_dir Character. Directory where the file will be written.
#'   Default \code{"."}.
#' @param output_file Character. Filename. Default \code{"R2_Comparison.xlsx"}.
#'
#' @return Invisibly returns \code{NULL}. Called for its side effect of
#'   writing an Excel file.
#'
#' @details
#' \strong{Columns included:} Batch_ID, Molecule_Prefix, Original_R2_Norm,
#' Original_R2_Unnorm, New_R2_Norm, New_R2_Unnorm, Avg_R2_Gain_Batch,
#' Avg_R2_Gain_Rounded, Improvement_Flag, Removed_Calibrators, Norm_Slope,
#' Unnorm_Slope, Norm_Y_Int, Unnorm_Y_Int.
#'
#' \strong{What to modify:} \code{out_dir} and \code{output_file} only.
#'
#' @examples
#' \dontrun{
#' models <- run_calibration(all_data, max_remove = 2)
#' export_r2_table(models, out_dir = "results/")
#' }
#'
#' @export
export_r2_table <- function(model_params,
                            out_dir     = ".",
                            output_file = "R2_Comparison.xlsx") {

  if (!dir.exists(out_dir)) {
    stop("Output directory does not exist: ", out_dir)
  }

  out_path <- file.path(out_dir, output_file)

  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "R2_Comparison")
  openxlsx::writeData(wb, sheet = "R2_Comparison",
                      x = model_params, withFilter = FALSE)

  # Apply header styling (bold + gray) and auto-fit columns
  header_style <- openxlsx::createStyle(
    textDecoration = "bold",
    fgFill         = "#BFBFBF"
  )
  openxlsx::addStyle(
    wb, sheet = "R2_Comparison", style = header_style,
    rows = 1, cols = 1:ncol(model_params), gridExpand = TRUE
  )
  openxlsx::freezePane(wb, sheet = "R2_Comparison", firstRow = TRUE)
  openxlsx::setColWidths(wb, sheet = "R2_Comparison",
                         cols = 1:ncol(model_params), widths = "auto")

  openxlsx::saveWorkbook(wb, out_path, overwrite = TRUE)
  message("Written: ", out_path)
  invisible(NULL)
}


# ── export_batch_info ─────────────────────────────────────────────────────────
#
#' Export the full batch data table to Excel
#'
#' Writes the complete \code{All_Batches_Subtracted} data frame — every row
#' and column — to a single-sheet Excel workbook with a bold, gray header
#' row and auto-fitted column widths. This is the master output table
#' containing all raw signals, background-subtracted signals, calibration
#' metadata, calculated concentrations, and ug/g values.
#'
#' @param all_batches_subtracted A data frame as returned by
#'   \code{calculate_concentrations()}.
#' @param out_dir Character. Directory where the file will be written.
#'   Default \code{"."}.
#' @param output_file Character. Filename.
#'   Default \code{"Total_Batch_Info.xlsx"}.
#'
#' @return Invisibly returns \code{NULL}. Called for its side effect of
#'   writing an Excel file.
#'
#' @details
#' \strong{File size note:} This table contains one row per replicate per
#' analyte per batch and can be large for multi-batch projects. If Excel
#' performance is slow, consider exporting as CSV instead using
#' \code{write.csv(all_data, "Total_Batch_Info.csv")}.
#'
#' \strong{What to modify:} \code{out_dir} and \code{output_file} only.
#'
#' @examples
#' \dontrun{
#' export_batch_info(all_data, out_dir = "results/")
#' }
#'
#' @export
export_batch_info <- function(all_batches_subtracted,
                              out_dir     = ".",
                              output_file = "Total_Batch_Info.xlsx") {

  if (!dir.exists(out_dir)) {
    stop("Output directory does not exist: ", out_dir)
  }

  out_path <- file.path(out_dir, output_file)

  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "All_Batches")
  openxlsx::writeData(wb, sheet = "All_Batches",
                      x = all_batches_subtracted, withFilter = FALSE)

  # Bold gray header + freeze + auto-width
  header_style <- openxlsx::createStyle(
    textDecoration = "bold",
    fgFill         = "#BFBFBF"
  )
  openxlsx::addStyle(
    wb, sheet = "All_Batches", style = header_style,
    rows = 1, cols = 1:ncol(all_batches_subtracted), gridExpand = TRUE
  )
  openxlsx::freezePane(wb, sheet = "All_Batches", firstRow = TRUE)
  openxlsx::setColWidths(wb, sheet = "All_Batches",
                         cols    = 1:ncol(all_batches_subtracted),
                         widths  = "auto")

  openxlsx::saveWorkbook(wb, out_path, overwrite = TRUE)
  message("Written: ", out_path)
  invisible(NULL)
}


# ── export_wide_concentrations ────────────────────────────────────────────────
#
#' Export Unknown-only results to two Excel workbooks (normalized, unnormalized)
#'
#' Writes the primary deliverable tables as two workbooks, one per signal
#' type, so normalized and unnormalized results are never mixed up:
#' \itemize{
#'   \item \code{<name>_Normalized.xlsx}   (from \code{Norm_ug_Per_Gram})
#'   \item \code{<name>_Unnormalized.xlsx} (from \code{Unnorm_ug_Per_Gram})
#' }
#' where \code{<name>} is \code{output_file} without its extension.
#'
#' Each workbook has three sheets with identical rows (one per Unknown
#' replicate, same order and batch colors):
#' \describe{
#'   \item{ug_per_g / ug_per_mL}{Concentration per sample amount, e.g.
#'         \code{PE (ug/mL)}.}
#'   \item{Total_ug}{Total ug of each polymer in the sample
#'         (concentration x sample amount), e.g. \code{PE (ug)}, plus a last
#'         column \code{Total Detected Polymers (ug)}, the sum across
#'         polymers.}
#'   \item{Sample_Info}{Sample weight (g) or volume (mL) per replicate.}
#' }
#' The concentration and Total_ug sheets also carry the sample amount
#' beside each sample name.
#'
#' @param all_batches_subtracted A data frame as returned by
#'   \code{calculate_concentrations()}.
#' @param out_dir Character. Directory where the files will be written.
#'   Default \code{"."}.
#' @param output_file Character. Base filename; \code{_Normalized} and
#'   \code{_Unnormalized} are added before the extension.
#'   Default \code{"Final_Sample_Data_Output.xlsx"}.
#' @param sample_unit Character. Whether samples are measured by weight
#'   (\code{"g"}: results in ug/g) or by volume (\code{"mL"}: results in
#'   ug/mL). Sets the labels only; the amount comes from
#'   \code{Unknown_Weight} in Batch_Info. Default \code{"g"}.
#' @param digits Integer. Significant figures shown. Default \code{3}.
#'
#' @return Invisibly returns the two file paths. Called for its side effect
#'   of writing Excel files.
#'
#' @details
#' \strong{Total ug:} each polymer's ug = its concentration x the sample
#' amount, computed from unrounded concentrations and then rounded, so the
#' total does not accumulate rounding error. The total is the sum of the
#' per-polymer ug in that row. If a sample's amount is missing, its ug
#' values and total are left blank.
#'
#' \strong{Unknown-only filter:} Only \code{Replicate_Type == "Unknown"}
#' rows are included, and the internal standard (IS) is excluded.
#'
#' \strong{Negative concentrations:} Below-blank values are reported as 0
#' (and contribute 0 to totals). The full data including negatives is
#' preserved in \code{Total_Batch_Info.xlsx}.
#'
#' @examples
#' \dontrun{
#' export_wide_concentrations(all_data, out_dir = "results/", sample_unit = "mL")
#' }
#'
#' @export
export_wide_concentrations <- function(all_batches_subtracted,
                                       out_dir     = ".",
                                       output_file = "Final_Sample_Data_Output.xlsx",
                                       sample_unit = c("g", "mL"),
                                       digits      = 3) {

  sample_unit <- match.arg(sample_unit)
  mu_g        <- "µg"
  conc_unit   <- paste0(mu_g, "/", sample_unit)            # µg/g or µg/mL
  conc_sheet  <- paste0("ug_per_", sample_unit)            # ug_per_g / ug_per_mL
  amount_col  <- if (sample_unit == "g") "Sample_Weight (g)" else "Sample_Volume (mL)"
  total_col   <- paste0("Total Detected Polymers (", mu_g, ")")
  id_cols     <- c("Batch_ID", "Replicate_Name")

  if (!dir.exists(out_dir)) {
    stop("Output directory does not exist: ", out_dir)
  }

  # Sample amount per Unknown replicate (the value each result is per)
  sample_info <- all_batches_subtracted %>%
    dplyr::filter(Replicate_Type == "Unknown") %>%
    dplyr::distinct(Batch_ID, Replicate_Name, Unknown_Weight) %>%
    .arrange_replicates()
  names(sample_info)[names(sample_info) == "Unknown_Weight"] <- amount_col

  base_name <- tools::file_path_sans_ext(output_file)
  ext       <- tools::file_ext(output_file)
  if (!nzchar(ext)) ext <- "xlsx"
  written   <- character(0)

  for (signal in c("Normalized", "Unnormalized")) {
    calc_col <- if (signal == "Normalized") "Norm_ug_Per_Gram" else "Unnorm_ug_Per_Gram"

    # Full-precision concentrations (negatives/NA -> 0), IS excluded
    conc <- build_wide(all_batches_subtracted, calc_col = calc_col, digits = NULL)
    if (nrow(conc) == 0) next
    conc     <- dplyr::left_join(conc, sample_info, by = id_cols)
    polymers <- setdiff(names(conc), c(id_cols, amount_col))
    amount   <- conc[[amount_col]]

    # Total ug per polymer = concentration x sample amount; then row total
    ug <- conc
    for (p in polymers) ug[[p]] <- conc[[p]] * amount
    ug[[total_col]] <- ifelse(is.na(amount), NA_real_,
                              rowSums(as.data.frame(ug[polymers]), na.rm = TRUE))

    # Round for display only, after all arithmetic is done
    round_cols <- function(df, cols) {
      for (cc in cols) df[[cc]] <- signif(df[[cc]], digits)
      df
    }
    conc <- round_cols(conc, polymers)
    ug   <- round_cols(ug, c(polymers, total_col))

    # Column order and unit-labelled headers
    conc <- conc[, c(id_cols, amount_col, polymers)]
    ug   <- ug[,   c(id_cols, amount_col, polymers, total_col)]
    names(conc)[match(polymers, names(conc))] <- paste0(polymers, " (", conc_unit, ")")
    names(ug)[match(polymers, names(ug))]     <- paste0(polymers, " (", mu_g, ")")

    # Write workbook
    out_path <- file.path(out_dir, paste0(base_name, "_", signal, ".", ext))
    wb <- openxlsx::createWorkbook()
    sheets <- list(conc, ug, sample_info)
    names(sheets) <- c(conc_sheet, "Total_ug", "Sample_Info")
    for (s in names(sheets)) {
      openxlsx::addWorksheet(wb, s)
      openxlsx::writeData(wb, sheet = s, x = sheets[[s]], withFilter = FALSE)
      .style_sheet_by_batch(wb, sheet = s, df = sheets[[s]])
    }
    # Emphasize the total column
    openxlsx::addStyle(
      wb, sheet = "Total_ug",
      style = openxlsx::createStyle(textDecoration = "bold"),
      rows = seq_len(nrow(ug) + 1), cols = ncol(ug),
      gridExpand = TRUE, stack = TRUE
    )

    openxlsx::saveWorkbook(wb, out_path, overwrite = TRUE)
    message("Written: ", out_path, " (", nrow(conc), " samples; sheets: ",
            paste(names(sheets), collapse = ", "), ")")
    written <- c(written, out_path)
  }

  invisible(written)
}
