#'Data Generating Process used to validate and estimate known dynamic copulas with deterministic trend to be estimated with the RWE.
#'
#' @param family The copula family to be used in order to generate a time varying copula parameter series and its marginals.
#' @param omega The origin point of our stochastic copula parameter process. For constrained copulas, it is better if kept in reasonable bounds.
#' @param beta The auto-regressive component of the copula parameter process, should not be anywhere outside (-0.9,0.9).
#' @param alpha The coefficient controlling the amount of randomness introduced by the random walk in the copula parameter process.
#' @param begin The value used for the initialisation of the stochastic copula process. It should be set accordingly to the copula bounds and behaviour.
#' @param df The degrees of freedom used if @param family == Student.
#' @param tren_period The length in number of observation where the sinusoidal trend will occur.
#' @param noise_sd The standard deviation of the white noise introducing randomness.
#'
#' @return A data.frame with stochastic copula estimates :
#' \describe{
#'   \item{X1}{Corresponding marginal 1}
#'   \item{X2}{Corresponding marginal 2}
#'   \item{Parameter}{Estimated dynamic parameter time series}
#'   }
#'@export
DGPCopula <- function(family = c("Normal", "Frank", "amh", "Clayton", "Gumbel","Student","Joe"),
                j = 500,
                omega,
                beta,
                alpha,
                begin,
                df = 8,
                trend_period = 100,
                noise_sd = 0.5
) {
  U <- matrix(NA, nrow = j, ncol = 2)
  est <- rep(NA, j)
  est[1] <- begin
  family <- match.arg(family)

  if (family == "Normal") {
    cop <- copula::normalCopula(param = est[1], dim = 2)
    U[1, ] <- copula::rCopula(1, cop)

    for (t in 2:j) {
      trend_val <- sin(2 * pi * t / trend_period)
      int <- omega + beta * est[t - 1] + alpha * rnorm(1, 0, noise_sd) + trend_val
      est[t] <- (1 - exp(-int)) / (1 + exp(-int))
      cop <- copula::normalCopula(param = est[t], dim = 2)
      U[t, ] <- copula::rCopula(1, cop)
    }
  } else if (family == "Student") {


    cop <- copula::tCopula(param = est[1], dim = 2, df = df, df.fixed = TRUE)
    U[1, ] <- copula::rCopula(1, cop)

    for (t in 2:j) {
      trend_val <- sin(2 * pi * t / trend_period)
      int <- omega + beta * est[t - 1] + alpha * rnorm(1, 0, noise_sd) + trend_val
      est[t] <- (1 - exp(-int)) / (1 + exp(-int))   # maps R -> (-1,1)

      cop <- copula::tCopula(param = est[t], dim = 2, df = df, df.fixed = TRUE)
      U[t, ] <- copula::rCopula(1, cop)
    }

  } else if (family == "Joe") {

    # Joe needs theta >= 1
    cop <- copula::joeCopula(param = est[1], dim = 2)
    U[1, ] <- copula::rCopula(1, cop)

    for (t in 2:j) {
      trend_val <- sin(2 * pi * t / trend_period)

      # unconstrained latent index
      int <- omega + beta * log(est[t - 1] - 1) + alpha * rnorm(1, 0, noise_sd) + trend_val

      # map R -> [1, +inf)
      est[t] <- 1 + exp(int)

      cop <- copula::joeCopula(param = est[t], dim = 2)
      U[t, ] <- copula::rCopula(1, cop)
    }

  } else if (family == "Frank") {
    cop <- copula::frankCopula(param = est[1], dim = 2)
    U[1, ] <- copula::rCopula(1, cop)

    for (t in 2:j) {
      trend_val <- sin(2 * pi * t / trend_period)

      est[t] <- omega + beta * est[t - 1] + alpha * rnorm(1, 0, noise_sd) + trend_val
      cop <- copula::frankCopula(param = est[t], dim = 2)
      U[t, ] <- copula::rCopula(1, cop)
    }

  } else if (family == "amh") {
    cop <- copula::amhCopula(param = est[1], dim = 2)
    U[1, ] <- copula::rCopula(1, cop)

    for (t in 2:j) {
      trend_val <- sin(2 * pi * t / trend_period)
      int <- omega + beta * est[t - 1] + alpha * rnorm(1, 0, noise_sd) + trend_val
      est[t] <- (1 - exp(-int)) / (1 + exp(-int))
      cop <- copula::amhCopula(param = est[t], dim = 2)
      U[t, ] <- copula::rCopula(1, cop)
    }

  } else if (family == "Clayton") {
    cop <- copula::claytonCopula(param = est[1], dim = 2)
    U[1, ] <- copula::rCopula(1, cop)
    for (t in 2:j) {
      trend_val <- sin(2 * pi * t / trend_period)
      int <- omega + beta * (1 / exp(est[t - 1])) + alpha * rnorm(1, 0, noise_sd) + trend_val
      est[t] <- exp(int)
      cop <- copula::claytonCopula(param = est[t], dim = 2)
      U[t, ] <- copula::rCopula(1, cop)
    }

  } else if (family == "Gumbel") {
    cop <- copula::gumbelCopula(param = est[1], dim = 2)
    U[1, ] <- copula::rCopula(1, cop)
    for (t in 2:j) {
      trend_val <- sin(2 * pi * t / trend_period)
      int <- omega + beta * (1 / (exp(est[t - 1]) + 1)) + alpha * rnorm(1, 0, noise_sd) + trend_val
      est[t] <- exp(int) + 1
      cop <- copula::gumbelCopula(param = est[t], dim = 2)
      U[t, ] <- copula::rCopula(1, cop)
    }
  }

  return(data.frame(X1 = U[, 1], X2 = U[, 2], Parameter = est))
}
