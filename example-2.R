############################################################
## Fixed-beta estimation of subject random effects b_i
## Model: Y_ik ~ Poisson(x_ik^T beta + b_i)
## x_ik ~ Poisson(5), several priors for b_i
## n = 50, multiple K_i designs
############################################################

n  <- 50
beta_true <- c(1.5, 0.7)
beta_fixed <- beta_true

# Common grid used by all methods.
b_grid <- seq(1, 13, length.out = 50)
dbetel_b_grid <- b_grid
dbetel_eps_values <- 0.35

############################
## 1) Helpers
############################

simulate_b_prior <- function(n, prior) {
  if (prior == "gaussian") {
    rnorm(n, mean = 5, sd = 1)
  } else if (prior == "gaussian_mixture") {
    z <- rbinom(n, size = 1, prob = 0.7)
    z * rnorm(n, mean = 4, sd = 1) + (1 - z) * rnorm(n, mean = 8, sd = 1)
  } else if (prior == "heavy_tailed") {
    5 + rt(n, df = 1)
  } else if (prior == "outlier_10pct") {
    outlier <- rbinom(n, size = 1, prob = 0.1)
    rnorm(n, mean = 5, sd = 1) + outlier * rnorm(n, mean = 10, sd = 1)
  } else {
    stop("Unknown prior: ", prior, call. = FALSE)
  }
}

log_true_prior_density <- function(b, prior) {
  if (prior == "gaussian") {
    dnorm(b, mean = 5, sd = 1, log = TRUE)
  } else if (prior == "gaussian_mixture") {
    log(
      0.7 * dnorm(b, mean = 4, sd = 1) +
        0.3 * dnorm(b, mean = 8, sd = 1)
    )
  } else if (prior == "heavy_tailed") {
    dt(b - 5, df = 1, log = TRUE)
  } else if (prior == "outlier_10pct") {
    log(
      0.9 * dnorm(b, mean = 5, sd = 1) +
        0.1 * dnorm(b, mean = 15, sd = sqrt(2))
    )
  } else {
    stop("Unknown prior: ", prior, call. = FALSE)
  }
}

simulate_poisson_mixed_data <- function(Ki_vec, beta, prior = "gaussian",
                                        seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  n <- length(Ki_vec)
  b_true <- simulate_b_prior(n, prior)
  X_list <- vector("list", n)
  Y_list <- vector("list", n)

  for (i in 1:n) {
    X_i <- cbind(1, rpois(Ki_vec[i], lambda = 5))
    eta_i <- as.vector(X_i %*% beta + b_true[i])
    lambda_i <- pmax(eta_i, 1e-8)
    Y_i <- rpois(Ki_vec[i], lambda_i)

    X_list[[i]] <- X_i
    Y_list[[i]] <- Y_i
  }

  list(X_list = X_list, Y_list = Y_list, b_true = b_true, Ki_vec = Ki_vec)
}

estimate_b_mle <- function(beta, X_list, Y_list, lower = 0, upper = 10) {
  n <- length(X_list)
  b_hat <- numeric(n)

  for (i in 1:n) {
    X_i <- X_list[[i]]
    Y_i <- Y_list[[i]]

    neg_loglik <- function(b) {
      lam <- as.vector(X_i %*% beta + b)
      lam <- pmax(lam, 1e-8)
      -sum(dpois(Y_i, lambda = lam, log = TRUE))
    }

    b_hat[i] <- optimize(neg_loglik, interval = c(lower, upper))$minimum
  }

  b_hat
}

estimate_b_map <- function(beta, X_list, Y_list, prior_mean = 5, prior_sd = 1,
                           lower = 0, upper = 10) {
  n <- length(X_list)
  b_hat <- numeric(n)

  for (i in 1:n) {
    X_i <- X_list[[i]]
    Y_i <- Y_list[[i]]

    neg_logpost <- function(b) {
      lam <- as.vector(X_i %*% beta + b)
      lam <- pmax(lam, 1e-8)
      loglik <- sum(dpois(Y_i, lambda = lam, log = TRUE))
      logprior <- dnorm(b, mean = prior_mean, sd = prior_sd, log = TRUE)
      -(loglik + logprior)
    }

    b_hat[i] <- optimize(neg_logpost, interval = c(lower, upper))$minimum
  }

  b_hat
}

estimate_b_map_true_prior <- function(beta, X_list, Y_list, prior,
                                      lower = 0, upper = 10) {
  n <- length(X_list)
  b_hat <- numeric(n)

  for (i in 1:n) {
    X_i <- X_list[[i]]
    Y_i <- Y_list[[i]]

    neg_logpost <- function(b) {
      lam <- as.vector(X_i %*% beta + b)
      lam <- pmax(lam, 1e-8)
      loglik <- sum(dpois(Y_i, lambda = lam, log = TRUE))
      -(loglik + log_true_prior_density(b, prior))
    }

    b_hat[i] <- optimize(neg_logpost, interval = c(lower, upper))$minimum
  }

  b_hat
}

fit_grid_prior_methods <- function(beta, X_list, Y_list, b_grid,
                                   dbetel_b_grid = b_grid,
                                   eps_values = 0.35,
                                   ridge_alpha = 1e-3,
                                   f_deconv_ridge = 1e-4,
                                   f_smooth = 0,
                                   solver_preference = c("CLARABEL", "ECOS", "SCS"),
                                   maxit_efron = 1000,
                                   maxit_dbetel = 300,
                                   dbetel_optim_method = "Nelder-Mead") {
  if (!requireNamespace("CVXR", quietly = TRUE)) {
    stop("Package CVXR is required for the D-BETEL fit.", call. = FALSE)
  }

  softmax <- function(z) {
    z <- z - max(z)
    ez <- exp(z)
    ez / sum(ez)
  }

  logsumexp <- function(v) {
    vmax <- max(v)
    vmax + log(sum(exp(v - vmax)))
  }

  choose_cvxr_solver <- function() {
    solvers <- CVXR::installed_solvers()
    solver <- solver_preference[solver_preference %in% solvers][1]

    if (is.na(solver)) {
      stop(
        "No compatible CVXR solver is installed. Install CLARABEL, ECOSolveR, or SCS.",
        call. = FALSE
      )
    }

    solver
  }

  subject_loglik_matrix <- function(beta, X_list, Y_list, b_grid) {
    n <- length(X_list)
    m <- length(b_grid)
    out <- matrix(NA_real_, n, m)

    for (i in 1:n) {
      X_i <- X_list[[i]]
      Y_i <- Y_list[[i]]

      for (j in 1:m) {
        lam <- as.vector(X_i %*% beta + b_grid[j])
        lam <- pmax(lam, 1e-8)
        out[i, j] <- sum(dpois(Y_i, lambda = lam, log = TRUE))
      }
    }

    out
  }

  posterior_b_means <- function(beta, g, X_list, Y_list, b_grid) {
    ll_mat <- subject_loglik_matrix(beta, X_list, Y_list, b_grid)
    n <- nrow(ll_mat)
    b_hat <- numeric(n)
    logg <- log(pmax(g, 1e-300))

    for (i in 1:n) {
      logw <- logg + ll_mat[i, ]
      logw <- logw - logsumexp(logw)
      w <- exp(logw)
      b_hat[i] <- sum(b_grid * w)
    }

    b_hat
  }

  pooled_total_pmf <- function(beta, g, X_list, b_grid, t_support) {
    n <- length(X_list)
    pmf <- rep(0, length(t_support))

    for (i in 1:n) {
      pmf_i <- rep(0, length(t_support))

      for (j in seq_along(b_grid)) {
        lam_vec <- as.vector(X_list[[i]] %*% beta + b_grid[j])
        lam_vec <- pmax(lam_vec, 1e-8)
        mu_tot <- sum(lam_vec)
        pmf_i <- pmf_i + g[j] * dpois(t_support, lambda = mu_tot)
      }

      pmf <- pmf + pmf_i
    }

    pmf / n
  }

  total_convolution_matrix <- function(beta, X_list, b_grid, t_support) {
    n <- length(X_list)
    P <- matrix(0, nrow = length(t_support), ncol = length(b_grid))

    for (j in seq_along(b_grid)) {
      pmf_j <- rep(0, length(t_support))

      for (i in 1:n) {
        lam_vec <- as.vector(X_list[[i]] %*% beta + b_grid[j])
        lam_vec <- pmax(lam_vec, 1e-8)
        pmf_j <- pmf_j + dpois(t_support, lambda = sum(lam_vec))
      }

      P[, j] <- pmf_j / n
    }

    P
  }

  fit_f_modeling_npmle <- function(T_obs, t_support, cvxr_solver) {
    P <- total_convolution_matrix(beta, X_list, b_grid, t_support)
    f_hat <- tabulate(match(T_obs, t_support), nbins = length(t_support))
    f_hat <- f_hat + f_smooth
    f_hat <- f_hat / sum(f_hat)

    m <- length(b_grid)
    g <- CVXR::Variable(m, nonneg = TRUE)
    roughness <- 0

    if (m >= 3) {
      D2 <- diff(diag(m), differences = 2)
      roughness <- sum(CVXR::square(D2 %*% g))
    }

    objective <- CVXR::Minimize(
      sum(CVXR::square(P %*% g - f_hat)) + f_deconv_ridge * roughness
    )
    prob <- CVXR::Problem(objective, list(sum(g) == 1))
    CVXR::psolve(prob, solver = cvxr_solver)

    if (CVXR::status(prob) %in% c("optimal", "optimal_inaccurate")) {
      g_hat <- as.numeric(CVXR::value(g))
      g_hat <- pmax(g_hat, 0)
      g_hat <- g_hat / sum(g_hat)
    } else {
      g_hat <- rep(1 / m, m)
    }

    list(
      g = g_hat,
      f_hat = f_hat,
      f_fit = as.numeric(P %*% g_hat),
      P = P,
      status = CVXR::status(prob)
    )
  }

  ll_mat <- subject_loglik_matrix(beta, X_list, Y_list, b_grid)

  efron_obj <- function(alpha) {
    g <- softmax(alpha)
    logg <- log(pmax(g, 1e-300))
    ll <- 0

    for (i in 1:nrow(ll_mat)) {
      ll <- ll + logsumexp(logg + ll_mat[i, ])
    }

    -(ll - ridge_alpha * sum(alpha^2))
  }

  solve_inner_dbetel <- function(g, T_obs, t_support, cvxr_solver, eps) {
    n <- length(T_obs)
    model_pmf <- pooled_total_pmf(beta, g, X_list, dbetel_b_grid, t_support)

    U <- sort(unique(c(T_obs, t_support)))
    L <- length(U)

    A_emp <- matrix(0, nrow = L, ncol = n)
    for (ell in 1:L) {
      A_emp[ell, ] <- as.numeric(T_obs == U[ell])
    }

    model_mass <- rep(0, L)
    for (ell in 1:L) {
      idx <- which(t_support == U[ell])
      if (length(idx) == 1) {
        model_mass[ell] <- model_pmf[idx]
      }
    }

    delta <- c(diff(U), 1)
    w <- CVXR::Variable(n, nonneg = TRUE)
    Fw <- cumsum(A_emp %*% w)
    G <- cumsum(model_mass)
    H <- sum(CVXR::entr(w))

    constraints <- list(
      sum(w) == 1,
      sum(abs(Fw - G) * delta) <= eps
    )

    prob <- CVXR::Problem(CVXR::Maximize(H), constraints)
    CVXR::psolve(prob, solver = cvxr_solver)

    if (CVXR::status(prob) %in% c("optimal", "optimal_inaccurate")) {
      list(
        w = as.numeric(CVXR::value(w)),
        H = as.numeric(CVXR::value(prob)),
        model_pmf = model_pmf
      )
    } else {
      list(
        w = rep(1 / n, n),
        H = -Inf,
        model_pmf = model_pmf
      )
    }
  }

  T_obs <- sapply(Y_list, sum)
  t_support <- 0:max(max(T_obs) + 10, 25)
  cvxr_solver <- choose_cvxr_solver()

  alpha0 <- rep(0, length(b_grid))

  fit_efron <- optim(
    par = alpha0,
    fn = efron_obj,
    method = "BFGS",
    control = list(maxit = maxit_efron, reltol = 1e-8)
  )

  g_efron <- softmax(fit_efron$par)
  b_efron <- posterior_b_means(beta, g_efron, X_list, Y_list, b_grid)

  fit_f_model <- fit_f_modeling_npmle(T_obs, t_support, cvxr_solver)
  b_f_model <- posterior_b_means(beta, fit_f_model$g, X_list, Y_list, b_grid)

  fit_one_dbetel <- function(eps) {
    alpha0_dbetel <- rep(0, length(dbetel_b_grid))

    dbetel_obj <- function(alpha) {
      g <- softmax(alpha)
      inner <- solve_inner_dbetel(g, T_obs, t_support, cvxr_solver, eps)
      val <- length(T_obs) * inner$H - ridge_alpha * sum(alpha^2)

      if (!is.finite(val)) {
        return(1e8)
      }

      -val
    }

    fit_dbetel <- optim(
      par = alpha0_dbetel,
      fn = dbetel_obj,
      method = dbetel_optim_method,
      control = list(maxit = maxit_dbetel, reltol = 1e-6)
    )

    g_dbetel <- softmax(fit_dbetel$par)
    b_dbetel <- posterior_b_means(beta, g_dbetel, X_list, Y_list, dbetel_b_grid)
    inner_dbetel <- solve_inner_dbetel(g_dbetel, T_obs, t_support, cvxr_solver, eps)

    list(
      fit = fit_dbetel,
      g = g_dbetel,
      b_hat = b_dbetel,
      weights = inner_dbetel$w,
      entropy = inner_dbetel$H,
      model_pmf = inner_dbetel$model_pmf,
      eps = eps
    )
  }

  dbetel_fits <- lapply(eps_values, fit_one_dbetel)
  names(dbetel_fits) <- paste0("eps_", eps_values)

  list(
    beta_fixed = beta,
    b_grid = b_grid,
    dbetel_b_grid = dbetel_b_grid,
    t_support = t_support,
    cvxr_solver = cvxr_solver,
    efron = list(
      fit = fit_efron,
      g = g_efron,
      b_hat = b_efron
    ),
    f_modeling_npmle = list(
      fit = fit_f_model,
      g = fit_f_model$g,
      b_hat = b_f_model,
      f_hat = fit_f_model$f_hat,
      f_fit = fit_f_model$f_fit,
      status = fit_f_model$status
    ),
    dbetel_by_eps = dbetel_fits,
    dbetel = dbetel_fits[[1]]
  )
}

############################
## 2) Case table
############################

evaluate_case <- function(case_name, Ki_vec, prior_name, seed) {
  dat <- simulate_poisson_mixed_data(
    Ki_vec, beta_fixed, prior = prior_name, seed = seed
  )

  b_hat_mle <- estimate_b_mle(
    beta_fixed, dat$X_list, dat$Y_list,
    lower = min(b_grid), upper = max(b_grid)
  )
  b_hat_map <- estimate_b_map_true_prior(
    beta_fixed, dat$X_list, dat$Y_list,
    prior = prior_name,
    lower = min(b_grid), upper = max(b_grid)
  )
  grid_prior_fit <- fit_grid_prior_methods(
    beta = beta_fixed,
    X_list = dat$X_list,
    Y_list = dat$Y_list,
    b_grid = b_grid,
    dbetel_b_grid = dbetel_b_grid,
    eps_values = dbetel_eps_values,
    maxit_efron = 1000,
    maxit_dbetel = 8
  )

  original_eps_name <- paste0("eps_", dbetel_eps_values[1])
  dbetel_error <- mean(
    abs(grid_prior_fit$dbetel_by_eps[[original_eps_name]]$b_hat - dat$b_true)
  )

  data.frame(
    Prior = prior_name,
    Case = case_name,
    Mean_K = mean(Ki_vec),
    Direct_MLE = mean(abs(b_hat_mle - dat$b_true)),
    Direct_MAP = mean(abs(b_hat_map - dat$b_true)),
    G_modeling = mean(abs(grid_prior_fit$efron$b_hat - dat$b_true)),
    F_modeling_NPMLE = mean(abs(grid_prior_fit$f_modeling_npmle$b_hat - dat$b_true)),
    D_BETEL = dbetel_error,
    Solver = grid_prior_fit$cvxr_solver,
    check.names = FALSE
  )
}

make_case_designs <- function(n) {
  list(
    "K_i = 1 for all i" = rep(1, n)
  )
}

case_designs <- make_case_designs(n)
prior_scenarios <- c(
  "gaussian",
  "gaussian_mixture",
  "heavy_tailed",
  "outlier_10pct"
)
n_rep <- 25

replication_results <- do.call(
  rbind,
  lapply(
    seq_along(prior_scenarios),
    function(prior_idx) {
      do.call(
        rbind,
        lapply(
          seq_along(case_designs),
          function(case_idx) {
            do.call(
              rbind,
              lapply(
                seq_len(n_rep),
                function(rep_idx) {
                  evaluate_case(
                    case_name = names(case_designs)[case_idx],
                    Ki_vec = case_designs[[case_idx]],
                    prior_name = prior_scenarios[prior_idx],
                    seed = 10000 + 1000 * prior_idx + 100 * case_idx + rep_idx
                  )
                }
              )
            )
          }
        )
      )
    }
  )
)

method_cols <- c(
  "Direct_MLE", "Direct_MAP", "G_modeling",
  "F_modeling_NPMLE", "D_BETEL"
)

summarize_prior <- function(prior_name) {
  rows <- replication_results[replication_results$Prior == prior_name, ]
  out <- data.frame(
    Prior = prior_name,
    Case = rows$Case[1],
    Mean_K = mean(rows$Mean_K),
    check.names = FALSE
  )

  for (method in method_cols) {
    vals <- rows[[method]]
    out[[method]] <- sprintf("%.4f (%.4f)", mean(vals), sd(vals))
  }

  out
}

results <- do.call(rbind, lapply(prior_scenarios, summarize_prior))
results$Mean_K <- round(results$Mean_K, digits = 4)

cat("\n========================\n")
cat("Fixed beta used for all cases:\n")
print(beta_fixed)

cat("\nMean absolute error for b_i by prior with K_i = 1 across",
    n_rep, "replications:\n")
cat("D-BETEL epsilon:", dbetel_eps_values[1], "\n")
cat("Entries are mean (sd).\n")
print(results, row.names = FALSE)
