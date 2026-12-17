.adaptive_glasso_cv <- function(
    x,
    lam.min.ratio = 0.01,
    nfolds = 5L,
    tol = 1e-4,
    maxit = 10000L,
    cores = 1L
) {

  n <- nrow(x)
  p <- ncol(x)

  # 1. Construct the lambda grid
  S <- ((n - 1) / n) * stats::cov(x)
  diag(S) <- 0

  lambda_max <- max(abs(S))
  lambda_min <- lam.min.ratio * lambda_max

  lambdas <- 10^seq(
    log10(lambda_min),
    log10(lambda_max),
    length.out = 10L
  )

  # 2. Construct fixed cross-validation folds
  indices <- sample.int(n)
  boundaries <- floor((0:nfolds) * n / nfolds)

  folds <- lapply(seq_len(nfolds), function(k) {
    indices[seq.int(boundaries[k] + 1L, boundaries[k + 1L])]
  })

  # 3. Define the fold-fitting function
  fit_fold <- function(valid_idx) {

    train <- x[-valid_idx, , drop = FALSE]
    valid <- x[valid_idx, , drop = FALSE]

    center <- colMeans(train)

    train <- sweep(train, 2L, center, "-")
    valid <- sweep(valid, 2L, center, "-")

    S_train <- crossprod(train) / nrow(train)
    S_valid <- crossprod(valid) / nrow(valid)

    S_off <- S_train
    diag(S_off) <- 0

    alpha <- min(lambdas[1] / max(abs(S_off)), 1)

    W <- (1 - alpha) * S_train
    diag(W) <- diag(S_train)

    Omega <- diag(p)
    errors <- numeric(length(lambdas))

    # Fit the lambda sequence using warm starts
    for (j in seq_along(lambdas)) {

      fit <- glasso::glasso(
        s = S_train,
        rho = lambdas[j],
        nobs = n,
        thr = tol,
        maxit = maxit,
        penalize.diagonal = FALSE,
        start = "warm",
        w.init = W,
        wi.init = Omega,
        trace = FALSE
      )

      W <- fit$w
      Omega <- fit$wi

      errors[j] <- (n / 2) * (
        sum(Omega * S_valid) -
          as.numeric(
            determinant(Omega, logarithm = TRUE)$modulus
          )
      )
    }

    errors
  }


  # 4. Serial or parallel cross-validation
  if (!is.numeric(cores) || length(cores) != 1L ||
      !is.finite(cores) || cores < 1 ||
      cores != floor(cores)) {
    stop("cores must be a positive integer.")
  }

  cores <- as.integer(min(cores, nfolds))

  # Retain only the objects required by each worker
  environment(fit_fold) <- list2env(
    list(
      x = x,
      n = n,
      p = p,
      lambdas = lambdas,
      tol = tol,
      maxit = maxit
    ),
    parent = baseenv()
  )

  if (cores == 1L) {
    results <- lapply(folds, fit_fold)
  } else {
    cl <- parallel::makeCluster(cores, type = "PSOCK")
    on.exit(parallel::stopCluster(cl), add = TRUE)

    results <- parallel::parLapply(cl, folds, fit_fold)
  }

  cv_error <- do.call(cbind, results)
  mean_error <- rowMeans(cv_error)

  # 5. Return cross-validation results
  list(
    Lambdas = lambdas,
    CV.error = cv_error,
    AVG.error = mean_error,
    lambda = lambdas[which.min(mean_error)],
    folds = folds
  )
}
