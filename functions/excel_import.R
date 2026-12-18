#' Read an Excel worksheet and validate its column headers
#'
#' Imports a worksheet using the default type inference of
#' \code{readxl::read_excel()} and removes leading and trailing whitespace from
#' its column names. The first non-empty row is read as the header row.
#'
#' @param path Character string specifying the path to an Excel workbook in
#'   \code{.xls} or \code{.xlsx} format.
#' @param sheet Worksheet name or one-based worksheet position to import.
#'
#' @return A data frame with the imported values, the original column order and
#'   trimmed column names. Column types are inferred by \code{readxl}; character
#'   columns are not converted to factors. Age, sex, category and analyte columns
#'   are not assigned or standardized by this function.
#'
#' @details The worksheet must contain at least three columns with non-empty,
#'   unique names after trimming whitespace. Missing, empty or duplicated names,
#'   including those caused by merged header cells, cause an error with guidance
#'   on correcting the headers. Workbook and worksheet errors from
#'   \code{readxl::read_excel()} are propagated to the caller.
read_excel_dataset <- function(path, sheet) {
  dataset <- readxl::read_excel(
    path, sheet = sheet, .name_repair = "minimal"
  )
  labels <- trimws(names(dataset))
  if (length(labels) < 3L || anyNA(labels) || any(!nzchar(labels)) ||
      anyDuplicated(labels)) {
    stop(paste(
      "The first data row must contain at least three non-empty, unique column names.",
      "Merged cells may cause problems.",
      "If the column headers themselves are merged, unmerge them and give each column a name before uploading again."
    ), call. = FALSE)
  }
  names(dataset) <- labels
  as.data.frame(dataset, stringsAsFactors = FALSE)
}
