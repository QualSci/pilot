#' Save Replicate-Experiment results to files
#'
#' Writes the tables and plots returned by [repexp_efficacy()] or
#' [repexp_potency()] to a folder: `CalcData.csv`, `Stats.csv`, `MSxTbl.csv`,
#' `MDPlot.png` (6 x 4 in) and `CorrPlot.png` (4 x 4 in).
#'
#' Unlike the source `repexp.save()`, which always wrote under a `Reports`
#' folder in the working directory, this function writes only to the folder
#' you name.
#'
#' @param report A list returned by [repexp_efficacy()] or
#'   [repexp_potency()].
#' @param dir Folder to write to. It is created if it does not exist.
#' @return The paths of the files written, invisibly.
#' @export
#' @examples
#' set.seed(1)
#' res <- repexp_efficacy(sim_msd(32, msd = 20))
#' out_dir <- file.path(tempdir(), "repexp-example")
#' repexp_save(res, out_dir)
#' list.files(out_dir)
#' unlink(out_dir, recursive = TRUE)
repexp_save <- function(report, dir) {
  needed <- c("Data", "Stats", "MSx_Tbl", "MDPlot", "CorrPlot")
  if (!is.list(report) || !all(needed %in% names(report))) {
    stop(
      "`report` must be the list returned by repexp_efficacy() or ",
      "repexp_potency().",
      call. = FALSE
    )
  }
  if (!is.character(dir) || length(dir) != 1 || is.na(dir) || !nzchar(dir)) {
    stop("`dir` must be a single folder path.", call. = FALSE)
  }
  if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)
  }

  paths <- file.path(
    dir,
    c("CalcData.csv", "Stats.csv", "MSxTbl.csv", "MDPlot.png", "CorrPlot.png")
  )
  utils::write.csv(report[["Data"]], paths[1], row.names = FALSE)
  utils::write.csv(report[["Stats"]], paths[2], row.names = FALSE)
  utils::write.csv(report[["MSx_Tbl"]], paths[3], row.names = FALSE)
  ggplot2::ggsave(
    filename = paths[4], plot = report[["MDPlot"]],
    height = 4, width = 6, units = "in"
  )
  ggplot2::ggsave(
    filename = paths[5], plot = report[["CorrPlot"]],
    height = 4, width = 4, units = "in"
  )
  invisible(paths)
}
