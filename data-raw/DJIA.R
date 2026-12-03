# Prepare the DJIA_networks dataset from the repository root.
# Default: package the supplied statistic counts with their weekly dates.
#   source("data-raw/DJIA.R")
# Optional: reconstruct from ecp::DJIA and compare with the supplied counts.
#   options(bcmlr.rebuild_djia = TRUE)
#   source("data-raw/DJIA.R")
#   options(bcmlr.rebuild_djia = NULL)
# The reconstruction follows the original Simulations_RealApp/DJIA_network.R
# and https://github.com/allenkei/CPDstergm_demo/blob/main/experiment_real.R.
# R/DJIA.R supplies the dataset documentation; R/DJIA.R and data-raw/DJIA.R are different.

local({
  if (!file.exists("DESCRIPTION") ||
      read.dcf("DESCRIPTION", fields = "Package")[1, 1] != "bcmlr") {
    stop("Run this script from the bcmlr repository root.")
  }

  input_file <- "Simulations_RealApp/DJIA_net_stats_matrix.rds"
  date_list <- seq.Date(as.Date("2007-01-01"), as.Date("2010-01-04"),
                        by = "week")
  stat_names <- c("Edges", "Triangles", "Homophily")

  validate_counts <- function(x) {
    x <- as.matrix(x)
    if (!is.numeric(x) || !identical(dim(x), c(158L, 3L)) ||
        any(!is.finite(x)) || any(x < 0 | x != floor(x))) {
      stop("Expected a finite 158-by-3 matrix of nonnegative integer counts.")
    }
    if (!is.null(colnames(x)) && !identical(colnames(x), stat_names)) {
      stop("Statistic columns must be ordered Edges, Triangles, Homophily.")
    }
    storage.mode(x) <- "double"
    colnames(x) <- stat_names
    rownames(x) <- NULL
    x
  }

  if (isTRUE(getOption("bcmlr.rebuild_djia", FALSE))) {
    if (!requireNamespace("ecp", quietly = TRUE)) {
      stop("Install the suggested package 'ecp' to reconstruct the statistics.")
    }
    source_data <- new.env(parent = emptyenv())
    utils::data("DJIA", package = "ecp", envir = source_data)
    returns <- as.matrix(source_data$DJIA$market)
    source_dates <- as.Date(source_data$DJIA$dates)
    if (ncol(returns) != 29L || length(source_dates) < nrow(returns)) {
      stop("The structure of ecp::DJIA differs from the original input.")
    }
    source_dates <- source_dates[seq_len(nrow(returns))]
    if (anyNA(source_dates) || anyDuplicated(source_dates) ||
        any(diff(source_dates) >= 0)) {
      stop("Expected distinct source dates in reverse chronological order.")
    }
    endpoints <- match(range(date_list), source_dates)
    if (anyNA(endpoints)) stop("The required DJIA dates are unavailable.")
    rows <- seq.int(endpoints[1], endpoints[2])
    if (!identical(unname(source_dates[rows]), date_list) ||
        any(rows + 3L > nrow(returns))) {
      stop("Source windows do not align with the 158 original weekly labels.")
    }

    # Preserve native rows i:(i + 3), labelled by source_dates[i].
    # Source dates decrease, so windows extend toward earlier dates.
    # Changing this convention would change the data used in the analysis.
    networks <- lapply(rows, function(i) {
      window <- returns[i:(i + 3L), , drop = FALSE]
      if (any(!is.finite(window))) stop("A return window contains missing values.")
      correlations <- stats::cor(window)
      if (any(!is.finite(correlations))) stop("A window has undefined correlations.")
      adjacency <- 1 * (correlations < 0)
      diag(adjacency) <- 0
      adjacency
    })

    cumulative_degree <- Reduce(`+`, lapply(networks, rowSums))
    status <- ifelse(cumulative_degree > stats::median(cumulative_degree), "H", "M")
    same_status <- outer(status, status, `==`)
    net_stats <- t(vapply(networks, function(adjacency) {
      c(Edges = sum(adjacency) / 2,
        Triangles = sum((adjacency %*% adjacency) * adjacency) / 6,
        Homophily = sum(adjacency * same_status) / 2)
    }, numeric(3)))
    net_stats <- validate_counts(net_stats)

    if (file.exists(input_file)) {
      supplied <- validate_counts(readRDS(input_file))
      if (!identical(net_stats, supplied)) {
        stop("Reconstructed statistics differ from the supplied RDS; nothing was saved.")
      }
      message("All 474 reconstructed counts match the supplied RDS exactly.")
    }
  } else {
    if (!file.exists(input_file)) {
      stop("The supplied RDS is missing; restore it or enable bcmlr.rebuild_djia.")
    }
    net_stats <- validate_counts(readRDS(input_file))
  }

  stopifnot(length(date_list) == nrow(net_stats), all(diff(date_list) == 7))
  DJIA_networks <- list(net_stats = net_stats, date_list = date_list)
  dir.create("data", showWarnings = FALSE)
  save(DJIA_networks, file = "data/DJIA_networks.rda", compress = "xz", version = 2)
  message("Saved data/DJIA_networks.rda (158 rows, 3 statistics, aligned Date labels).")
})
