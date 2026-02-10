#'This package is designed to provide a stable rolling window estimation function for bivariate copulas, handled by the Copula and VineCopula packages.
#'
#' @param dataset Numeric, must be a two column table or matrix containing marginals, i.e. rank-transformed into uniform data.
#' @param copula The Copula family used for the rolling window estimation, currently supported are Normal, Student, Frank, Joe, Clayton; Gumbel and AMH.
#' @param window Numeric, The window sized used for the rolling window estimation.
#' @param o The optimisation method used in the computation of the copula parameter, by default L-BFGS-B is used but, Nelder-Mead, BFGS, CG, SANN, Brent and L-BFGS are available as well.
#' @param workers number of CPU cores used when using @param use_parallel, set to 1 if NULL.
#' @param use_parallel Method for computing rolling windows, TRUE will compute them in parallel, FALSE will compute then sequentially.
#' @param compute_se Whether or not Standard Errors of the copulas are computed
#' @param bivariate_only Whether to use only the first two columns of the dataset.
#' @param student_df used only if @param copula == Student, corresponds to the number of degrees of freedom used to fit the Student copula, if left empty it is estimated once on the full sample via BiCopSelect(..., family = t).
#'
#' @return A data.frame with rolling window estimates :
#'
#' \describe{
#'   \item{paramest}{Estimated copula parameter}
#'   \item{Tauest}{Implied Kendall's tau}
#'   \item{Rhoest}{Implied Spearman's rho}
#'   \item{Std.Err}{Standard error (if computed)}
#'   \item{LogLik}{Log-likelihood value}
#' }
#' @export
rollingtheta <- function(dataset, copula, window, o = NULL, workers = NULL,
                         use_parallel = TRUE, compute_se = FALSE,
                         bivariate_only = TRUE, student_df = NULL) {
  if (!is.matrix(dataset)) dataset <- as.matrix(dataset)
  if (!is.numeric(dataset)) stop("`dataset` must be coercible to a numeric matrix.")
  if (ncol(dataset) < 2) stop("The dataset must be at least bivariate.")

  valid_copula <- c("Clayton","Frank","Joe","Gumbel","amh","Normal","Student")
  if (!copula %in% valid_copula) stop("This copula has not been added yet!")


  valid_methods <- c("Nelder-Mead","BFGS","L-BFGS-B","CG","SANN","Brent","L-BFGS")
  if (is.null(o) || !o %in% valid_methods) {

    o <- "auto"
    message("Optimization method omitted/invalid; using Brent for 1D else L-BFGS-B.")
  }

  window <- as.integer(window); if (is.na(window) || window < 2) stop("`window` >= 2.")
  n <- nrow(dataset)
  if (window > n) stop("`window` must not exceed nrow(dataset).")


  if (bivariate_only) {
    dataset <- dataset[, 1:2, drop = FALSE]
  }
  p <- ncol(dataset)


  base_copula <- switch(copula,
                        "Clayton" = copula::claytonCopula(dim = p),
                        "Frank"   = copula::frankCopula(dim = p),
                        "Gumbel"  = copula::gumbelCopula(dim = p),
                        "amh"     = copula::amhCopula(dim = p),
                        "Normal"  = copula::normalCopula(dim = p),
                        "Student" = NULL,
                        NULL
  )
  is_student <- identical(copula, "Student")

  if (is_student && !requireNamespace("VineCopula", quietly = TRUE)) {
    stop("Student copula requires 'VineCopula'.")
  }


  if (is_student) {
    if (is.null(student_df)) {

      est_once <- tryCatch(
        VineCopula::BiCopSelect(dataset[,1], dataset[,2], familyset = 2L),
        error = function(e) NULL
      )
      if (!is.null(est_once) && is.finite(est_once$par2)) {
        student_df <- max(3, round(est_once$par2))
      } else {
        student_df <- 8L
      }
    }
    base_copula <- copula::tCopula(dim = p, df = student_df)
  }


  param_bounds <- switch(copula,
                         "Clayton" = c( 1e-6,  50),
                         "Frank"   = c(-50,    50),
                         "Gumbel"  = c( 1+1e-6, 50),
                         "amh"     = c(-0.999, 0.999),
                         "Joe"     = c( 1+1e-6, 50),
                         "Normal"  = c(-0.999, 0.999),
                         "Student" = c(-0.999, 0.999),
                         NULL
  )

  # Use iTau for stable, good starting values
  init_from_tau <- function(tau) {
    # guard tau to open interval where needed
    tau <- max(min(tau,  0.999), -0.999)
    cop <- if (is_student) base_copula else base_copula
    # iTau fails for Frank at tau=0 → nudge
    if (identical(copula, "Frank") && abs(tau) < 1e-6) tau <- 1e-6
    as.numeric(copula::iTau(cop, tau))
  }

  idx_seq <- seq.int(window, n)

  # Decide optimization method once
  one_dimensional <- TRUE   # all listed families here fit a single parameter (rho/theta)
  optim_method <- if (o == "auto") if (one_dimensional) "Brent" else "L-BFGS-B" else o
  use_bounds   <- (optim_method == "Brent") || grepl("L-BFGS", optim_method)

  # inner worker
  compute_window <- function(t) {
    idx <- (t - window + 1L):t
    window_data <- dataset[idx, , drop = FALSE]

    if (anyNA(window_data)) {
      return(c(paramest = NA_real_, Tauest = NA_real_, Rhoest = NA_real_,
               SE = NA_real_, LL = NA_real_))
    }

    tau_corr <- suppressWarnings(stats::cor(window_data[,1L], window_data[,2L], method = "kendall"))
    if (!is.finite(tau_corr)) {
      return(c(paramest = NA_real_, Tauest = NA_real_, Rhoest = NA_real_,
               SE = NA_real_, LL = NA_real_))
    }

    init <- init_from_tau(tau_corr)

    # For 1D families we can give bounds to speed up/robustify
    lower <- upper <- NULL
    if (use_bounds && !is.null(param_bounds)) {
      lower <- param_bounds[1L]; upper <- param_bounds[2L]
      # keep init inside bounds
      if (!is.na(init)) init <- min(max(init, lower + 1e-8), upper - 1e-8)
    }

    fit <- tryCatch(
      copula::fitCopula(
        base_copula, window_data,
        method        = "ml",
        optim.method  = optim_method,
        start         = init,
        lower         = lower,
        upper         = upper,
        estimate.variance = compute_se   # avoid Hessian unless requested
      ),
      error = function(e) NULL
    )

    if (is.null(fit) || !is.finite(fit@loglik)) {
      return(c(paramest = NA_real_, Tauest = NA_real_, Rhoest = NA_real_,
               SE = NA_real_, LL = NA_real_))
    }

    se_hat <- if (isTRUE(compute_se)) {
      # fit@var.est may be present when estimate.variance=TRUE
      se <- tryCatch({
        ve <- fit@var.est
        if (is.null(ve)) {
          vc <- stats::vcov(fit)
          sqrt(diag(vc))[1L]
        } else sqrt(ve)[1L]
      }, error = function(e) NA_real_)
      se
    } else NA_real_

    c(
      paramest = as.numeric(fit@estimate)[1L],
      Tauest   = copula::tau(fit@copula),
      Rhoest   = copula::rho(fit@copula),
      SE       = se_hat,
      LL       = fit@loglik
    )
  }

  # Parallel setup
  use_parallel <- isTRUE(use_parallel) && length(idx_seq) > 1L
  results <- NULL

  if (use_parallel) {
    if (!requireNamespace("parallel", quietly = TRUE)) {
      warning("`parallel` unavailable; falling back to sequential.")
      use_parallel <- FALSE
    }
  }

  if (use_parallel) {
    worker_total <- if (is.null(workers)) max(1L, parallel::detectCores() - 1L) else max(1L, as.integer(workers))
    worker_total <- min(worker_total, length(idx_seq))
    if (worker_total == 1L) {
      use_parallel <- FALSE
    } else {
      cl <- parallel::makeCluster(worker_total)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      # Export only what's needed; libraries once
      parallel::clusterExport(
        cl,
        varlist = c("dataset","window","compute_window","idx_seq"),
        envir = environment()
      )
      parallel::clusterEvalQ(cl, { library(copula); NULL })
      if (is_student) parallel::clusterEvalQ(cl, { library(VineCopula); NULL })
      results <- parallel::parLapply(cl, idx_seq, compute_window)
    }
  }

  if (!use_parallel) {
    results <- lapply(idx_seq, compute_window)
  }

  results <- do.call(rbind, results)
  colnames(results) <- c("paramest","Tauest","Rhoest","Std.Err","LogLik")
  as.data.frame(results, row.names = NULL)
}


