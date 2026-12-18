# Loops for reflim() and zlog()
#
# The following example demonstrates the use of the reflim.loop() and zlog.loop() functions:
#
# reflim.loop(): Computes reference limits for each column of the dataset.
# zlog.loop(): Calculates the zlog values for each individual value in the dataset using the reference limits from reflim.loop.

### EXAMPLE ###

# # Load the required library
# library(reflimR)
# 
# # Step 1: Extract relevant columns from the dataset
# xx <- livertests[, 4:11]
# # Step 2: Compute reference limits for each column
# reflim.loop.results <- reflim.loop(xx)
# # Step 3: Calculate zlog values for each individual value
# zlog.loop.results <- zlog.loop(xx, reflim.loop.results)
# 
# # Use targets
# targets <- targetvalues[,c(1,3,4)]
# colnames(targets) <- c("analyte", "ll", "ul")
# reflim.loop.results <- reflim.loop(xx, targets = targets)

### FUNCTIONS ###

#' Estimate or verify reference limits for each laboratory analyte
#'
#' Applies \code{reflim_with_warnings()} to each column of a data frame. Values
#' are converted with \code{parse_numeric_values()} before estimation, and errors
#' are recorded separately for each analyte so that other columns can still be
#' processed.
#'
#' @param xx Data frame with one laboratory analyte per column and unique column
#'   names. Exclude metadata columns such as category, age and sex. Numeric
#'   columns and text representations of numbers, including decimal commas, are
#'   accepted; non-numeric entries such as \code{"<5"} become \code{NA}.
#' @param lognormal Logical; if \code{TRUE}, assume a lognormal distribution; if
#'   \code{FALSE}, assume a normal distribution. Default is \code{NULL}, which
#'   lets \code{reflimR::reflim()} select the distribution for each analyte.
#' @param targets Optional data frame with an \code{analyte} column matching the
#'   column names of \code{xx}, lower target limits in column 2 and upper target
#'   limits in column 3. The first matching row is used for each analyte. When
#'   supplied, an analyte without a matching row receives an error result.
#'   Default is \code{NULL}, which estimates limits without target verification.
#' @param perc.trunc Numeric percentage of the presumed reference distribution
#'   to truncate from each tail, passed to \code{reflimR::reflim()}.
#'   Default is 2.5.
#' @param n.min Minimum sample size requested for reference limit estimation,
#'   passed to \code{reflimR::reflim()}. Default is 200; the underlying function
#'   handles smaller samples and reports associated warnings or unavailable
#'   estimates.
#' @param apply.rounding Logical; if \code{TRUE}, round estimated limits and
#'   associated intervals. Default is \code{TRUE}.
#' @param plot.it Logical; if \code{TRUE}, create a reference interval plot for
#'   each successfully processed analyte. Default is \code{TRUE}.
#' @param plot.all Logical; if \code{TRUE}, display plots for all estimation
#'   steps. Passed to \code{reflimR::reflim()}; default is \code{FALSE}.
#' @param print.n Logical; if \code{TRUE}, annotate plots with the number of
#'   observations remaining after truncation. Default is \code{TRUE}.
#' @param main Character string for the plot title. Its value is currently
#'   replaced for each column by \code{"Reference intervals for <analyte>"}.
#'   The formal default is \code{"Reference intervals"}.
#' @param xlab Character string for the x-axis label, shared by all analyte
#'   plots. Default is \code{"x"}.
#'
#' @return A named list with one element per analyte. Successful elements contain
#'   the report from \code{reflimR::reflim()} with captured warning messages:
#' \describe{
#'   \item{stats}{Estimated mean and standard deviation, or \code{meanlog} and
#'     \code{sdlog}, and numbers of usable observations before and after
#'     truncation.}
#'   \item{lognormal}{Whether a lognormal distribution was selected.}
#'   \item{limits}{Estimated reference limits and their equivalence limits.}
#'   \item{targets}{Target reference limits and their equivalence limits, if
#'     target verification was requested.}
#'   \item{perc.norm}{Estimated percentage of observations belonging to the
#'     reference distribution.}
#'   \item{confidence.int}{Confidence intervals for the estimated reference
#'     limits.}
#'   \item{interpretation}{Descriptions of the deviations from target limits.}
#'   \item{remarks}{Notes about input data or unavailable estimates.}
#'   \item{warnings}{Unique warning messages captured during estimation.}
#' }
#'   If a column fails, its element instead contains \code{error}, a character
#'   string describing the failure. Estimation can also return a regular report
#'   with missing limits and explanatory remarks rather than raising an error.
#'
#' @details Total processing time is reported as a message. The helper functions
#'   in \code{functions.R} must be available before this function is called.
reflim.loop <- function(xx,
                        lognormal = NULL,
                        targets = NULL,
                        perc.trunc = 2.5,
                        n.min = 200,
                        apply.rounding = TRUE,
                        plot.it = TRUE,
                        plot.all = FALSE,
                        print.n = TRUE,
                        main = "Reference intervals",
                        xlab = "x") {
    # Check if input is a dataframe
    start_time <- Sys.time()
    if (!is.data.frame(xx))
        stop("Input xx must be a dataframe.")
    
    # Initialize an empty list to store results
    results <- list()
    
    # Loop through each column
    for (col_name in names(xx)) {
        results[[col_name]] <- tryCatch({
            targets_reflim <- NULL
            # If targets are provided, extract the corresponding ll and ul.
            if (!is.null(targets)) {
                target_row <- targets[targets$analyte == col_name, ]

                if (nrow(target_row) > 0) {
                    ll <- target_row[1, 2]
                    ul <- target_row[1, 3]
                    targets_reflim <- c(ll, ul)
                } else {
                    stop("No target values found for analyte: ", col_name)
                }
            }

            main <- paste0("Reference intervals for ", col_name)

            # Apply reflim to the column
            reflim_with_warnings(
                parse_numeric_values(xx[[col_name]]),
                lognormal = lognormal,
                targets = targets_reflim,
                perc.trunc = perc.trunc,
                n.min = n.min,
                apply.rounding = apply.rounding,
                plot.it = plot.it,
                plot.all = plot.all,
                print.n = print.n,
                main = main,
                xlab = xlab
            )
        },
        error = function(e) {
            # Store the error message in case of failure
            list(error = paste("Error:", conditionMessage(e)))
        })
    }
    
    end_time <- Sys.time()
    message("Total processing time: ", round(difftime(end_time, start_time, units = "secs"), 2), " seconds")

    return(results)
}

#' Calculate zlog values for each laboratory analyte
#'
#' Transforms each analyte using the corresponding reference limits from
#' \code{reflim.loop()}, retaining the original values beside their zlog values.
#' Numeric conversion affects only the calculation, not the original columns.
#'
#' @param xx Data frame with one laboratory analyte per column and unique column
#'   names matching \code{reflim_results}. Exclude metadata such as category, age
#'   and sex. Numeric columns and text representations of numbers are accepted;
#'   decimal commas are converted, while entries such as \code{"<5"} become
#'   \code{NA} for the calculation.
#' @param reflim_results Named list returned by \code{reflim.loop()}, or a list
#'   with the same structure. Each analyte report must contain \code{limits},
#'   whose first two elements are the lower and upper reference limits.
#'
#' @return A data frame with the same rows as \code{xx}. Each original analyte
#'   column is followed by a numeric zlog column named
#'   \code{"<analyte>_zlog"}. Colliding names are made unique with
#'   \code{make.unique()}. A missing report, missing limits or an error during
#'   calculation yields an all-\code{NA} zlog column and a diagnostic message.
#'   Non-finite, non-positive or unordered reference limits also yield an
#'   all-\code{NA} zlog column through \code{zlog()}.
#'
#' @details The numerical handling of individual measurements is delegated to
#'   \code{zlog()}: missing values remain \code{NA}, zero produces \code{-Inf},
#'   and negative values produce \code{NaN} with a warning. Total processing time
#'   is reported as a message. The helper functions in \code{functions.R} must be
#'   available before this function is called.
zlog.loop <- function(xx, reflim_results) {
    start_time <- Sys.time()
    # Check if input is a dataframe
    if (!is.data.frame(xx))
        stop("Input xx must be a dataframe.")
    
    # Initialize a list to store columns in the desired order
    sorted_results <- list()
    zlog_names <- tail(make.unique(c(names(xx), paste0(names(xx), "_zlog"))), ncol(xx))
    
    # Loop through each column
    for (col_index in seq_along(xx)) {
        col_name <- names(xx)[col_index]
        sorted_results[[col_name]] <- xx[[col_index]]
        zlog_column <- tryCatch({
            # Extract lower and upper limits from reflim_results
            limits <- reflim_results[[col_name]]$limits
            if (is.null(limits))
                stop(paste("No limits found for column:", col_name))
            
            lower.lim <- limits[[1]]
            upper.lim <- limits[[2]]
            
            # Keep original values, but calculate from numeric values. Text such
            # as "<5" becomes NA instead of leaving an artificial zero behind.
            numeric_values <- parse_numeric_values(xx[[col_index]])
            zlog(numeric_values, lower.lim, upper.lim)
        },
        error = function(e) {
            # Handle errors for the entire column
            message(paste(
                "Error processing column:",
                col_name,
                "-",
                e$message
            ))
            rep(NA_real_, nrow(xx))
        })
        sorted_results[[zlog_names[col_index]]] <- zlog_column
    }
    
    end_time <- Sys.time()
    message("Total processing time: ", round(difftime(end_time, start_time, units = "secs"), 2), " seconds")
    
    # Combine the sorted columns into a dataframe
    return(as.data.frame(sorted_results, check.names = FALSE))
}
