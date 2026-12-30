new_tx_ols <- function(y, X, tolerance = 1e-10) {
    X <- as.matrix(X)
    n <- length(y)
    p <- ncol(X)
    if (nrow(X) != n || any(!is.finite(X)) || any(!is.finite(y)))
        return(list(ok = FALSE, reason = "nonfinite_or_shape"))
    if (n <= p || p < 1L)
        return(list(ok = FALSE, reason = "insufficient_df"))
    scales <- sqrt(colSums(X^2))
    if (any(!is.finite(scales)) || any(scales == 0))
        return(list(ok = FALSE, reason = "zero_column"))
    normalized <- sweep(X, 2, scales, "/")
    q <- qr(normalized, tol = tolerance, LAPACK = FALSE)
    if (q$rank < p)
        return(list(ok = FALSE, reason = "rank_deficient"))
    condition <- rcond(qr.R(q))
    if (!is.finite(condition) || condition < tolerance)
        return(list(ok = FALSE, reason = "ill_conditioned", rcond = condition))
    beta <- drop(qr.coef(q, y))/scales
    residual <- drop(y - X %*% beta)
    list(ok = TRUE, beta = beta, residual = residual, rss = sum(residual^2), df = n - p, rank = p, rcond = condition)
}

new_tx_segments <- function(y, X, breaks = integer(), tolerance = 1e-10) {
    X <- as.matrix(X)
    n <- length(y)
    sics_assert(is.numeric(breaks) && all(is.finite(breaks)) && all(breaks == as.integer(breaks)) && identical(as.integer(breaks),
        sort(unique(as.integer(breaks)))) && all(breaks > 1L & breaks <= n), "TX breaks")
    points <- c(1L, as.integer(breaks), n + 1L)
    fits <- vector("list", length(points) - 1L)
    for (i in seq_along(fits)) {
        at <- seq.int(points[i], points[i + 1L] - 1L)
        fits[[i]] <- new_tx_ols(y[at], X[at, , drop = FALSE], tolerance)
        sics_assert(fits[[i]]$ok, paste("TX infeasible segment", i, fits[[i]]$reason))
    }
    list(breaks = as.integer(breaks), points = points, fits = fits, rss = sum(vapply(fits, `[[`, numeric(1), "rss")))
}

new_tx_ic <- function(rss, n, p, break_count, eta = 0) {
    sics_assert(length(rss) == 1L && is.finite(rss) && rss > 0, "TX RSS")
    n * log(rss/n) + p * break_count * (log(n) + 2 * eta * log(n * p))
}

new_tx_gfrs <- function(y, X, epsilon = 0.05, tolerance = 1e-10) {
    X <- as.matrix(X)
    n <- length(y)
    p <- ncol(X)
    sics_assert(is.finite(epsilon) && epsilon > 0 && epsilon < 0.5, "Invalid TX epsilon")
    eta <- 1 - log(n)/(3 * log(n * p))
    current <- new_tx_segments(y, X, tolerance = tolerance)
    current_ic <- new_tx_ic(current$rss, n, p, 0L, eta)
    selected_order <- integer()
    reason <- "no_admissible_candidate"
    repeat {
        dates <- seq.int(2L, n)
        for (anchor in c(1L, current$breaks, n)) dates <- dates[abs(dates - anchor) > n * epsilon]
        candidates <- list()
        scores <- rep(Inf, length(dates))
        for (j in seq_along(dates)) {
            date <- dates[j]
            segment <- findInterval(date, current$points)
            left <- seq.int(current$points[segment], date - 1L)
            right <- seq.int(date, current$points[segment + 1L] - 1L)
            a <- new_tx_ols(y[left], X[left, , drop = FALSE], tolerance)
            b <- new_tx_ols(y[right], X[right, , drop = FALSE], tolerance)
            ok <- isTRUE(a$ok) && isTRUE(b$ok)
            if (ok)
                scores[j] <- current$rss - current$fits[[segment]]$rss + a$rss + b$rss
            candidates[[j]] <- list(date = date, segment = segment, ok = ok, left_reason = if (a$ok) NA_character_ else a$reason,
                right_reason = if (b$ok) NA_character_ else b$reason, rss = scores[j])
        }
        if (!any(is.finite(scores))) {

            break
        }
        j <- which.min(scores)
        proposed <- sort(c(current$breaks, dates[j]))
        proposed_ic <- new_tx_ic(scores[j], n, p, length(proposed), eta)
        accepted <- proposed_ic <= current_ic

        if (!accepted) {
            reason <- "EBIC_increased"
            break
        }
        selected_order <- c(selected_order, as.integer(dates[j]))
        current <- new_tx_segments(y, X, as.integer(proposed), tolerance)
        sics_assert(abs(current$rss - scores[j]) < 1e-08 * max(1, current$rss), "TX local/global RSS mismatch")
        current_ic <- new_tx_ic(current$rss, n, p, length(proposed), eta)
    }
    list(breaks = current$breaks, order = selected_order, fit = current, epsilon = epsilon, eta = eta,
        stop_reason = reason)
}

new_tx_design <- function(X, breaks = integer()) {
    X <- as.matrix(X)
    n <- nrow(X)
    sics_assert(is.numeric(breaks) && all(is.finite(breaks)) && all(breaks == as.integer(breaks)) && identical(as.integer(breaks),
        sort(unique(as.integer(breaks)))) && all(breaks > 1 & breaks <= n), "TX cumulative design dates invalid")
    result <- X
    for (date in breaks) result <- cbind(result, X * as.numeric(seq_len(n) >= date))
    result
}

new_tx_bea <- function(y, X, breaks, tolerance = 1e-10) {
    X <- as.matrix(X)
    n <- length(y)
    p <- ncol(X)
    current <- new_tx_segments(y, X, breaks, tolerance)
    current_ic <- new_tx_ic(current$rss, n, p, length(breaks))
    while (length(current$breaks)) {
        rss <- ic <- numeric(length(current$breaks))
        for (j in seq_along(current$breaks)) {
            fit <- new_tx_segments(y, X, current$breaks[-j], tolerance)
            rss[j] <- fit$rss
            ic[j] <- new_tx_ic(rss[j], n, p, length(current$breaks) - 1L)
        }
        j <- which.min(ic)
        accepted <- ic[j] <= current_ic

        if (!accepted)
            break
        current <- new_tx_segments(y, X, current$breaks[-j], tolerance)
        current_ic <- ic[j]
    }
    list(breaks = current$breaks, fit = current, bic = current_ic)
}

new_tx_agl <- function(y, X, breaks, gamma = 1, tolerance = 1e-10, solver_tolerance = 1e-14, kkt_tolerance = 1e-06) {
    sics_assert(requireNamespace("gglasso", quietly = TRUE), "gglasso")
    X <- as.matrix(X)
    n <- length(y)
    p <- ncol(X)
    m <- length(breaks)
    sics_assert(gamma > 0 && is.finite(gamma), "Invalid TX adaptive exponent")
    base <- new_tx_ols(y, X, tolerance)
    sics_assert(base$ok, paste("TX baseline failure", base$reason))
    if (m == 0L)
        return(list(breaks = integer(), reason = "no_GFRS_candidates", base = base))
    design <- new_tx_design(X, breaks)
    initial <- new_tx_ols(y, design, tolerance)
    sics_assert(initial$ok, paste("TX initial cumulative OLS failure", initial$reason))
    initial_blocks <- matrix(initial$beta, p, m + 1L)
    initial_norms <- sqrt(colSums(initial_blocks[, -1L, drop = FALSE]^2))
    eligible <- which(initial_norms > 0)
    if (!length(eligible))
        return(list(breaks = integer(), reason = "all_initial_jumps_exactly_zero", initial = initial))
    weights <- initial_norms[eligible]^(-gamma)
    sics_assert(all(is.finite(weights) & weights > 0), "TX adaptive group weights overflow")
    columns <- unlist(lapply(eligible, function(g) seq.int(g * p + 1L, (g + 1L) * p)))
    jumps <- design[, columns, drop = FALSE]
    baseline_qr <- qr(sweep(X, 2, sqrt(colSums(X^2)), "/"), tol = tolerance, LAPACK = FALSE)
    residualized_jumps <- qr.resid(baseline_qr, jumps)
    residualized_y <- qr.resid(baseline_qr, y)
    gradients_at_null <- matrix(2 * drop(crossprod(jumps, base$residual))/n, p, length(eligible))
    lambda_max <- max(sqrt(colSums(gradients_at_null^2))/weights)
    if (lambda_max == 0)
        return(list(breaks = integer(), reason = "zero_jump_gradient", initial = initial))
    sics_assert(is.finite(lambda_max) && lambda_max > 0, "TX lambda_max invalid")
    lambda <- exp(seq(log(lambda_max), log(lambda_max * 1e-04), length.out = 40L))
    fit <- gglasso::gglasso(x = residualized_jumps, y = residualized_y, group = rep(seq_along(eligible), each = p), pf = weights,
        loss = "ls", lambda = lambda/2, intercept = FALSE, eps = solver_tolerance, maxit = 10000000L, dfmax = length(eligible) +
            1L, pmax = length(eligible))
    sics_assert(fit$jerr == 0 && length(fit$lambda) == 40L, "TX AGL path")
    jump_coefficients <- as.matrix(fit$beta)
    solver_endpoint <- jump_coefficients[, 1L]
    jump_coefficients[, 1L] <- 0
    theta <- matrix(0, p * (m + 1L), 40L)
    theta[columns, ] <- jump_coefficients
    support <- vector("list", 40L)
    bic <- rss <- numeric(40L)
    kkt <- raw_kkt <- objective <- numeric(40L)
    for (l in seq_len(40L)) {
        base_at_lambda <- new_tx_ols(y - drop(jumps %*% jump_coefficients[, l]), X, tolerance)
        sics_assert(base_at_lambda$ok, "TX conditional base fit failed")
        theta[seq_len(p), l] <- base_at_lambda$beta
        residual <- drop(y - design %*% theta[, l])
        gradient <- matrix(2 * drop(crossprod(design, residual))/n, p, m + 1L)
        violations <- abs(gradient[, 1L])/max(1, max(abs(2 * crossprod(X, y)/n)))
        raw_violations <- abs(gradient[, 1L])
        for (j in seq_along(eligible)) {
            g <- eligible[j]
            beta_g <- theta[seq.int(g * p + 1L, (g + 1L) * p), l]
            norm_g <- sqrt(sum(beta_g^2))
            gradient_g <- gradient[, g + 1L]
            violation <- if (norm_g > 0)
                sqrt(sum((gradient_g - lambda[l] * weights[j] * beta_g/norm_g)^2))
            else max(0, sqrt(sum(gradient_g^2)) - lambda[l] * weights[j])
            raw_violations <- c(raw_violations, violation)
            violations <- c(violations, violation/max(1, lambda[l] * weights[j], sqrt(sum(gradient_g^2))))
        }
        kkt[l] <- max(violations)
        raw_kkt[l] <- max(raw_violations)
        sics_assert(kkt[l] <= kkt_tolerance, paste("TX AGL KKT failure at grid point", l, kkt[l]))
        blocks <- matrix(theta[, l], p, m + 1L)
        selected_groups <- which(colSums(blocks[, -1L, drop = FALSE]^2) > 0)
        support[[l]] <- as.integer(breaks[selected_groups])
        refit <- new_tx_segments(y, X, support[[l]], tolerance)
        rss[l] <- refit$rss
        bic[l] <- log(rss[l]/n) + log(n)/n * p * (length(support[[l]]) + 1L)
        objective[l] <- sum(residual^2)/n + lambda[l] * sum(weights * sqrt(colSums(blocks[, eligible + 1L, drop = FALSE]^2)))
    }
    chosen <- which.min(bic)
    endpoint_difference <- max(abs(solver_endpoint))
    sics_assert(endpoint_difference <= 1e-05 * max(1, max(abs(initial$beta))), "TX solver disagrees materially with the analytic lambda_max endpoint")
    list(breaks = support[[chosen]], chosen = chosen, lambda = lambda, package_lambda = lambda/2, lambda_max = lambda_max,
        initial = initial, initial_group_norms = initial_norms, eligible_groups = eligible, weights = weights, theta = theta,
        support = support, refit_rss = rss, bic = bic, objective = objective, kkt_relative = kkt, kkt_absolute = raw_kkt,
        solver_endpoint = solver_endpoint, analytic_endpoint_difference = endpoint_difference, baseline_unpenalized = TRUE,
        additional_intercept = FALSE)
}

new_tx_alasso <- function(y, X, lambda, gamma = 1, tolerance = 1e-10, solver_tolerance = 1e-12, kkt_tolerance = 1e-06) {
    sics_assert(requireNamespace("glmnet", quietly = TRUE), "glmnet")
    X <- as.matrix(X)
    n <- length(y)
    p <- ncol(X)
    sics_assert(length(lambda) > 0 && all(is.finite(lambda) & lambda > 0) && all(diff(lambda) <= 0), "TX ALasso lambda")
    initial <- new_tx_ols(y, X, tolerance)
    sics_assert(initial$ok, paste("TX ALasso initial OLS failure", initial$reason))
    sics_assert(gamma > 0 && is.finite(gamma), "Invalid TX ALasso adaptive exponent")
    eligible <- which(abs(initial$beta) > 0)
    weights <- abs(initial$beta[eligible])^(-gamma)
    sics_assert(all(is.finite(weights) & weights > 0), "TX coordinate weights overflow")
    coefficients <- matrix(0, p, length(lambda))
    package_lambda <- numeric()
    if (length(eligible) == 1L) {
        j <- eligible[1]
        xy <- sum(X[, j] * y)
        xx <- sum(X[, j]^2)
        coefficients[j, ] <- sign(xy) * pmax(abs(xy) - lambda * weights[1]/2, 0)/xx
    }
    else if (length(eligible) > 1L) {
        package_lambda <- lambda * sum(weights)/(2 * n * length(eligible))
        sics_assert(all(is.finite(package_lambda) & package_lambda > 0), "TX glmnet lambda overflow")
        fit <- glmnet::glmnet(X[, eligible, drop = FALSE], y, alpha = 1, lambda = package_lambda, penalty.factor = weights,
            standardize = FALSE, intercept = FALSE, thresh = solver_tolerance, maxit = 10000000L, dfmax = length(eligible) +
                1L, pmax = length(eligible))
        sics_assert(fit$jerr == 0 && length(fit$lambda) == length(lambda), "TX ALasso path")
        coefficients[eligible, ] <- as.matrix(fit$beta)
    }
    kkt <- objective <- numeric(length(lambda))
    polish <- vector("list", length(lambda))
    for (l in seq_along(lambda)) {
        if (length(eligible)) {
            polish[[l]] <- new_tx_lasso_polish(y, X[, eligible, drop = FALSE], weights, lambda[l], coefficients[eligible,
                l], kkt_tolerance/10)
            coefficients[eligible, l] <- polish[[l]]$beta
        }
        residual <- drop(y - X %*% coefficients[, l])
        gradient <- 2 * drop(crossprod(X[, eligible, drop = FALSE], residual))
        violation <- numeric(length(eligible))
        for (j in seq_along(eligible)) {
            beta_j <- coefficients[eligible[j], l]
            raw <- if (beta_j != 0)
                abs(gradient[j] - lambda[l] * weights[j] * sign(beta_j))
            else max(0, abs(gradient[j]) - lambda[l] * weights[j])
            violation[j] <- raw/max(1, abs(gradient[j]), lambda[l] * weights[j])
        }
        kkt[l] <- max(c(0, violation))
        sics_assert(kkt[l] <= kkt_tolerance, paste("TX ALasso KKT failure at grid point", l, kkt[l]))
        objective[l] <- sum(residual^2) + lambda[l] * sum(weights * abs(coefficients[eligible, l]))
    }
    list(coefficients = coefficients, initial = initial, eligible = eligible, weights = weights, lambda = lambda, package_lambda = package_lambda,
        kkt_relative = kkt, objective = objective, polish = polish, additional_intercept = FALSE, standardize = FALSE)
}

new_tx_lasso_polish <- function(y, X, weights, lambda, beta, kkt_tolerance = 1e-07, max_sweeps = 5000L) {
    X <- as.matrix(X)
    p <- ncol(X)
    scale <- sqrt(colSums(X^2))
    xs <- sweep(X, 2, scale, "/")
    gram <- crossprod(xs)
    xy <- drop(crossprod(xs, y))
    penalty <- lambda * weights/(2 * scale)
    b <- beta * scale
    before <- NA_real_
    initial_beta <- beta
    for (sweep in seq.int(0L, max_sweeps)) {
        residual <- drop(y - X %*% (b/scale))
        gradient <- 2 * drop(crossprod(X, residual))
        beta <- b/scale
        violation <- numeric(p)
        for (j in seq_len(p)) {
            raw <- if (beta[j] != 0)
                abs(gradient[j] - lambda * weights[j] * sign(beta[j]))
            else max(0, abs(gradient[j]) - lambda * weights[j])
            violation[j] <- raw/max(1, abs(gradient[j]), lambda * weights[j])
        }
        if (sweep == 0L)
            before <- max(violation)
        if (max(violation) <= kkt_tolerance)
            return(list(beta = beta, sweeps = sweep, relative_kkt_before = before, relative_kkt_after = max(violation), max_coefficient_adjustment = max(abs(beta -
                initial_beta)), support_changed = !identical(which(beta != 0), which(initial_beta != 0))))
        active <- which(b != 0)
        if (length(active)) {
            correction <- try(solve(gram[active, active, drop = FALSE], xy[active] - penalty[active] * sign(b[active]), tol = 0),
                silent = TRUE)
            if (!inherits(correction, "try-error") && all(is.finite(correction)) && all(sign(correction) == sign(b[active])))
                b[active] <- correction
        }
        for (j in seq_len(p)) {
            partial <- xy[j] - sum(gram[j, ] * b) + gram[j, j] * b[j]
            b[j] <- sign(partial) * max(abs(partial) - penalty[j], 0)/gram[j, j]
        }
    }
    stop("TX KKT", call. = FALSE)
}

new_tx_alasso_cv <- function(y, X, c_grid, T_reference = length(y), fold_count = 5L, gamma = 1, tolerance = 1e-10) {
    n <- length(y)
    X <- as.matrix(X)
    sics_assert(fold_count >= 3 && fold_count <= n && T_reference > exp(1), "Invalid TX CV scale/folds")
    sics_assert(length(c_grid) > 0 && all(is.finite(c_grid) & c_grid > 0), "Invalid TX c grid")
    c_grid <- sort(unique(c_grid), decreasing = TRUE)
    lambda <- c_grid * sqrt(T_reference)/log(log(T_reference))
    folds <- as.integer(ceiling(seq_len(n)/(n/fold_count)))
    loss <- matrix(NA_real_, fold_count, length(c_grid))
    records <- vector("list", fold_count)
    for (f in seq_len(fold_count)) {
        validation <- which(folds == f)
        training <- which(folds != f)
        fit <- new_tx_alasso(y[training], X[training, , drop = FALSE], lambda, gamma, tolerance)
        prediction <- X[validation, , drop = FALSE] %*% fit$coefficients
        loss[f, ] <- colMeans((y[validation] - prediction)^2)
        records[[f]] <- list(training = training, validation = validation, fit = fit, prediction = prediction)
    }
    mean_loss <- colMeans(loss)
    chosen <- which.min(mean_loss)
    list(c = c_grid[chosen], chosen = chosen, c_grid = c_grid, lambda = lambda, fold_ids = folds, fold_loss = loss, mean_loss = mean_loss,
        records = records, T_reference = T_reference)
}

tx_cv <- function(d) {
    y <- d$y
    X <- d$X
    n <- length(y)
    p <- ncol(X)
    g <- new_tx_gfrs(y, X, 0.1)
    a <- new_tx_agl(y, X, g$breaks)
    b <- new_tx_bea(y, X, a$breaks)
    pts <- b$fit$points
    grid <- sort(10^seq(-3, 3, length.out = 41), decreasing = TRUE)
    sse <- numeric(41)
    cvs <- list()
    for (k in seq_len(length(pts) - 1L)) {
        ix <- seq.int(pts[k], pts[k + 1] - 1L)
        cv <- new_tx_alasso_cv(y[ix], X[ix, , drop = FALSE], grid, T_reference = n)
        for (j in seq_along(cv$records)) {
            r <- cv$records[[j]]
            sse <- sse + colSums((y[ix[r$validation]] - r$prediction)^2)
        }
        cvs[[k]] <- cv
    }
    pick <- which.min(sse)
    lambda <- grid[pick] * sqrt(n)/log(log(n))
    B <- matrix(0, n, p)
    fits <- list()
    for (k in seq_len(length(pts) - 1L)) {
        ix <- seq.int(pts[k], pts[k + 1] - 1L)
        q <- new_tx_alasso(y[ix], X[ix, , drop = FALSE], lambda)
        B[ix, ] <- matrix(q$coefficients[, 1L], length(ix), p, byrow = TRUE)
        fits[[k]] <- q
    }
    list(path = B, intercepts = rep(0, n), breaks = b$breaks, gfrs = g, agl = a, bea = b, cv = cvs, grid = grid, loss = sse/n,
        selected = pick, c = grid[pick], boundary = pick %in% c(1L, 41L), fits = fits)
}

bp_fit <- function(d, screen) {
    n <- length(d$y)
    X <- d$X[, screen, drop = FALSE]
    minimum <- max(length(screen) + 2L, ceiling(0.1 * n))
    panel <- data.frame(y = d$y, X)
    full <- strucchange::breakpoints(y ~ ., data = panel, h = minimum)
    chosen <- strucchange::breakpoints(full)$breakpoints
    br <- as.integer(chosen[!is.na(chosen)] + 1L)
    pts <- c(1L, br, n + 1L)
    B <- matrix(0, n, ncol(d$X))
    inter <- numeric(n)
    fits <- list()
    for (k in seq_len(length(pts) - 1L)) {
        ix <- seq.int(pts[k], pts[k + 1] - 1L)
        q <- lm.fit(cbind(1, X[ix, , drop = FALSE]), d$y[ix])
        stopifnot(q$rank == length(screen) + 1L)
        B[ix, screen] <- matrix(q$coefficients[-1], length(ix), length(screen), byrow = TRUE)
        inter[ix] <- q$coefficients[1]
        fits[[k]] <- q
    }
    list(path = B, intercepts = inter, breaks = br, screen = screen, bic = BIC(full), fits = fits, minimum = minimum)
}

fusion<-function(d){
 if(!exists("python_command",mode="function"))source("R/auxiliary.R",local=TRUE)
 input<-jsonlite::toJSON(cbind(d$y,1,d$X),digits=NA)
 ret<-system2(python_command("numpy"),c("-B","appendix/c11/fusion.py"),input=input,stdout=TRUE)
 if(!is.null(attr(ret,"status")))stop("Fusion exited with status ",attr(ret,"status"),call.=FALSE)
 jsonlite::fromJSON(paste(ret,collapse=""))
}
compare18<-function(d,f){
 cols<-c('PCE','HD','RMSE')
 score<-function(z)criteria(d,list(beta=z$path,breaks=as.integer(z$breaks)))[cols]
 lb_compile()
 list(A=criteria(d,f)[cols],Refined=criteria(d,refine(d,f))[cols],TX=score(tx_cv(d)),BP=score(bp_fit(d,f$screen)),DP=score(lb_fit(d$y,d$X)),Fusion=score(fusion(d)))
}
