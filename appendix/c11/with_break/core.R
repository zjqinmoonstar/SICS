# Formal p32 with-break experiment: SICS, TX interface and SICS+BP.
candidates_new <- c(1.75, 1.8, 1.85, 1.9, 1.95, 2, 2.05, 2.1, 2.15, 2.2, 2.25, 2.3)

new_ols <- function(y, X) {
    X <- as.matrix(X)
    n <- length(y)
    p <- ncol(X)
    if (nrow(X) != n || n <= p + 1L || any(!is.finite(c(y, X)))) 
        return(list(ok = FALSE, rss = Inf, reason = "sample"))
    yc <- y - mean(y)
    xc <- sweep(X, 2, colMeans(X), "-")
    if (!p) 
        return(list(ok = TRUE, rss = sum(yc^2), beta = numeric(), intercept = mean(y)))
    sc <- sqrt(colSums(xc^2))
    if (any(sc == 0)) 
        return(list(ok = FALSE, rss = Inf, reason = "rank"))
    z <- sweep(xc, 2, sc, "/")
    q <- qr(z, tol = max(n, p) * .Machine$double.eps, LAPACK = FALSE)
    if (q$rank < p) 
        return(list(ok = FALSE, rss = Inf, reason = "rank"))
    b <- drop(qr.coef(q, yc))/sc
    list(ok = TRUE, rss = sum(qr.resid(q, yc)^2), beta = b, intercept = mean(y) - sum(colMeans(X) * b))
}

new_sics <- function(y, X, d) {
    X <- as.matrix(X)
    n <- length(y)
    p <- ncol(X)
    stopifnot(nrow(X) == n, p < n, d >= 1, d <= p, d == as.integer(d), all(is.finite(c(y, X))))
    yc <- y - mean(y)
    xc <- sweep(X, 2, colMeans(X), "-")
    sc <- sqrt(colSums(xc^2))
    if (sum(yc^2) == 0 || any(sc == 0)) 
        stop("SICS degenerate sample")
    z <- sweep(xc, 2, sc, "/")
    s <- svd(z)
    if (min(s$d) <= max(n, p) * .Machine$double.eps * max(s$d)) 
        stop("SICS rank failure")
    b <- drop(s$v %*% (crossprod(s$u, yc)/s$d))
    iv <- rowSums(sweep(s$v, 2, s$d, "/")^2)
    gain <- b^2/iv
    rss <- sum((yc - z %*% b)^2)
    list(selected = sort(order(-gain, seq_len(p))[seq_len(d)]), cc = 1 - (rss + gain)/sum(yc^2))
}

new_segment_rss <- function(y, X, breaks) {
    pts <- c(1L, sort(breaks), length(y) + 1L)
    sum(vapply(seq_len(length(pts) - 1L), function(i) {
        ix <- seq.int(pts[i], pts[i + 1L] - 1L)
        new_ols(y[ix], X[ix, , drop = FALSE])$rss
    }, numeric(1)))
}

new_delete <- function(initial, objective) {
    kept <- sort(initial)
    val <- objective(kept)
    if (!is.finite(val)) 
        stop("Initial IC infeasible")
    path <- list(list(kept = kept, ic = val))
    while (length(kept)) {
        v <- vapply(seq_along(kept), function(j) objective(kept[-j]), numeric(1))
        j <- which.min(v)
        if (!is.finite(v[j]) || v[j] > val) 
            break
        kept <- kept[-j]
        val <- v[j]
        path[[length(path) + 1L]] <- list(kept = kept, ic = val)
    }
    list(kept = kept, path = path)
}

lrs_select_scores <- function(centers, scores, h, M) {
    stopifnot(length(centers) == length(scores), length(h) == 1L, h >= 1L, h == as.integer(h), M >= 1L, M == as.integer(M), 
        !anyDuplicated(centers), all(is.finite(scores)))
    o <- order(centers)
    centers <- as.integer(centers[o])
    scores <- scores[o]
    chosen <- integer()
    available <- rep(TRUE, length(centers))
    for (k in seq_len(M)) {
        ix <- which(available)
        if (!length(ix)) 
            return(list(ok = FALSE, reason = "budget_exhausted", order = chosen, requested = M, achieved = length(chosen)))
        j <- ix[which.max(scores[ix])]
        b <- centers[j]
        chosen <- c(chosen, b)
        available[abs(centers - b) < h] <- FALSE
    }
    list(ok = TRUE, breaks = sort(chosen), order = chosen, requested = M, achieved = M)
}

lrs_candidates <- function(y, X, h, M) {
    X <- as.matrix(X)
    n <- length(y)
    p <- ncol(X)
    stopifnot(nrow(X) == n, all(is.finite(y)), all(is.finite(X)), h >= 1L, h == as.integer(h), M >= 1L, M == as.integer(M))
    if (2 * h > n || 2 * h <= p + 1L) 
        return(list(ok = FALSE, reason = "local_sample_size"))
    centers <- seq.int(h + 1L, n + 1L - h)
    scores <- numeric(length(centers))
    for (j in seq_along(centers)) {
        b <- centers[j]
        ix <- seq.int(b - h, b + h - 1L)
        z <- cbind(1, X[ix, , drop = FALSE])
        norms <- sqrt(colSums(z^2))
        if (any(norms == 0)) 
            return(list(ok = FALSE, reason = "local_rank", center = b))
        z <- sweep(z, 2, norms, "/")
        tol <- max(dim(z)) * .Machine$double.eps
        q <- qr(z, tol = tol, LAPACK = FALSE)
        if (q$rank < ncol(z)) 
            return(list(ok = FALSE, reason = "local_rank", center = b))
        scores[j] <- sum(qr.resid(q, y[ix])^2)
    }
    ans <- lrs_select_scores(centers, scores, h, M)
    ans$centers <- centers
    ans$scores <- scores
    ans
}

acc_predict <- function(fit, X, train_times, validation_times) {
    boundaries <- if (length(fit$breaks)) 
        vapply(fit$breaks, function(b) mean(train_times[c(b - 1L, b)]), numeric(1))
    else numeric()
    regime <- findInterval(validation_times, boundaries) + 1L
    vapply(seq_along(validation_times), function(i) {
        r <- fit$regimes[[regime[i]]]
        r$fit$intercept + sum(X[i, r$selected] * r$fit$beta)
    }, numeric(1))
}

fold30 <- function(n, w) {
    id <- ((seq_len(n) - 1L)%/%w)%%5L
    lapply(0:4, function(k) {
        v <- which(id == k)
        list(train = setdiff(seq_len(n), v), validation = v)
    })
}

screen30 <- function(y, X) {
    n <- length(y)
    p <- ncol(X)
    ds <- seq.int(ceiling(2.5 * log(n)), floor(5 * log(n)))
    ds <- ds[ds < p]
    if (!length(ds)) 
        ds <- as.integer(p - 1L)
    stopifnot(length(ds) > 0, min(ds) >= 1, max(ds) < p, min(ds) <= max(ds))
    ss <- lapply(c(1L, 5L, 10L), function(w) {
        a <- which(((seq_len(n) - 1L)%/%w)%%2L == 0L)
        b <- setdiff(seq_len(n), a)
        sets <- lapply(ds, function(d) list(A = new_sics(y[a], X[a, , drop = FALSE], d)$selected, B = new_sics(y[b], X[b, 
            , drop = FALSE], d)$selected))
        v <- vapply(seq_along(ds), function(j) {
            d <- ds[j]
            (length(intersect(sets[[j]]$A, sets[[j]]$B)) - d * d/p)/(d - d * d/p)
        }, numeric(1))
        list(width = w, A = a, B = b, sets = sets, scores = v)
    })
    scores <- rowMeans(do.call(cbind, lapply(ss, `[[`, "scores")))
    j <- order(-scores, ds)[1L]
    list(d = ds[j], candidates = ds, scores = scores, selected = j, details = ss)
}

pick30 <- function(L, M, stage, pooled = L) {
    good <- which(rowSums(is.finite(L) & L >= 0) == ncol(L))
    if (!length(good)) 
        stop("NO_VALID_CV_CANDIDATE")
    if (stage == 2L) {
        s <- rowMeans(L)
        j <- good[order(s[good], M[good], good)[1L]]
    }
    else {
        s <- rep(Inf, nrow(L))
        for (jj in good) {
            v <- L[jj, ]
            m <- max(v)
            s[jj] <- if (m == 0) 
                0
            else m * sqrt(mean((v/m)^2))
        }
        j <- good[order(s[good], rowMeans(pooled)[good], good)[1L]]
    }
    list(selected = j, eligible = good, scores = s)
}

segment_fit32 <- function(y, X, selected, a2) {
    pen <- a2 * sqrt(length(y))
    vs <- new_delete(selected, function(g) new_ols(y, X[, g, drop = FALSE])$rss + length(g) * pen)
    fit <- new_ols(y, X[, vs$kept, drop = FALSE])
    if (!isTRUE(fit$ok)) 
        stop("IC2_OLS_FAILED")
    list(selected = vs$kept, fit = fit, path = vs$path, penalty = pen)
}

predict32 <- function(r, X) as.numeric(r$fit$intercept + X[, r$selected, drop = FALSE] %*% r$fit$beta)

final32 <- function(y, X, z) {
    f <- z$prefix
    pts <- c(1L, f$breaks, length(y) + 1L)
    f$regimes <- lapply(seq_len(length(pts) - 1L), function(s) {
        ids <- seq.int(pts[s], pts[s + 1L] - 1L)
        segment_fit32(y[ids], X[ids, , drop = FALSE], f$screen, z$stage3$a2[s])
    })
    f$actual$ni <- diff(pts)
    f$actual$omega2 <- vapply(f$regimes, `[[`, numeric(1), "penalty")
    f
}

reference_cv <- function(y, X, prefix) {
    candidates <- candidates_new
    pts <- c(1L, prefix$breaks, length(y) + 1L)
    K <- length(pts) - 1L
    details <- vector("list", K)
    chosen <- numeric(K)
    for (s in seq_len(K)) {
        ids <- seq.int(pts[s], pts[s + 1L] - 1L)
        fs <- fold30(length(ids), 1L)
        SSE <- matrix(Inf, length(candidates), 5)
        counts <- vapply(fs, function(f) length(f$validation), integer(1))
        errors <- matrix("", length(candidates), 5)
        if (any(counts <= 0)) 
            stop("EMPTY_FIXED_REGIME_VALIDATION")
        for (k in 1:5) for (j in seq_along(candidates)) tryCatch({
            tr <- ids[fs[[k]]$train]
            va <- ids[fs[[k]]$validation]
            r <- segment_fit32(y[tr], X[tr, , drop = FALSE], prefix$screen, candidates[j])
            sq <- (y[va] - predict32(r, X[va, , drop = FALSE]))^2
            if (any(!is.finite(sq)) || !is.finite(sum(sq))) 
                stop("INVALID_IC2_VALIDATION")
            SSE[j, k] <- sum(sq)
        }, error = function(e) {
            errors[j, k] <<- conditionMessage(e)
        })
        L <- sweep(SSE, 2, counts, "/")
        choice <- pick30(L, rep(1L, length(candidates)), 3L, L)
        chosen[s] <- candidates[choice$selected]
        details[[s]] <- list(ids = ids, folds = fs, sse = SSE, counts = counts, loss = L, choice = choice, errors = errors)
    }
    list(candidates = candidates, a2 = chosen, breaks = prefix$breaks, screen = prefix$screen, details = details, criterion = "For each fixed full-sample regime separately: minimum RMS of five within-regime heldout MSE, exact ties mean MSE then ascending a2 index; conditional CV, not full-pipeline out-of-fold risk.")
}

score_cache <- new.env(parent = emptyenv())

select_ch <- function(centers, scores, h, Ch, n) {
    ct <- 10L * centers
    radius <- as.integer(round(10 * Ch)) * h
    available <- rep(TRUE, length(centers))
    for (b in c(1L, n)) available[ct >= 10L * b - radius & ct < 10L * b + radius] <- FALSE
    chosen <- integer()
    for (k in 1:10) {
        ix <- which(available)
        if (!length(ix)) 
            break
        j <- ix[which.max(scores[ix])]
        b <- centers[j]
        chosen <- c(chosen, b)
        available[ct >= 10L * b - radius & ct < 10L * b + radius] <- FALSE
    }
    chosen
}

make_path <- function(y, X, d, ah, Ch) {
    n <- length(y)
    h <- as.integer(floor(ah * n^0.2))
    if (h <= d + 1L || 2L * h > n) 
        stop("ILLEGAL_H")
    key <- digest::digest(list(y, X, d, h), algo = "xxhash64")
    if (exists(key, envir = score_cache, inherits = FALSE)) 
        v <- get(key, envir = score_cache)
    else {
        selected <- new_sics(y, X, d)$selected
        z <- X[, selected, drop = FALSE]
        scan <- lrs_candidates(y, z, h, 1L)
        if (is.null(scan$centers) || is.null(scan$scores)) 
            stop("LOCAL_RSS_FAILED")
        v <- list(selected = selected, centers = scan$centers, scores = scan$scores)
        assign(key, v, envir = score_cache)
    }
    ord <- select_ch(v$centers, v$scores, h, Ch, n)
    if (!length(ord)) 
        stop("NO_SCAN_POINT")
    list(order = ord, selected = v$selected, h = h, Ch = Ch)
}

path_rss <- function(y, X, path) {
    z <- X[, path$selected, drop = FALSE]
    vapply(0:length(path$order), function(q) new_segment_rss(y, z, if (q) 
        sort(path$order[seq_len(q)])
    else integer()), numeric(1))
}

ratio_count <- function(rss, rho) {
    dd <- -diff(rss)
    stopifnot(all(is.finite(dd)), all(dd >= -1e-06))
    r <- (dd[-1] + rho)/(dd[-length(dd)] + rho)
    low <- which(r <= 0.5) + 1L
    list(q = if (length(low)) max(low) - 1L else length(dd), ratios = r, fallback = !length(low))
}

fit_A <- function(dat) {
    T <- length(dat$y)
    phase <- "screen30"
    d <- screen30(dat$y, dat$X)
    phase <- "joint CV"
    hc <- select_joint(dat$y, dat$X, d)
    ac <- hc
    phase <- "ratio"
    p <- make_path(dat$y, dat$X, d$d, hc$ah, hc$Ch)
    rss <- path_rss(dat$y, dat$X, p)
    rho <- ac$a1 * sqrt(T)
    rc <- ratio_count(rss, rho)
    bp <- sort(head(p$order, rc$q))
    bp0 <- bp
    phase <- "IC1"
    z <- dat$X[, p$selected, drop = FALSE]
    objective <- function(b) new_segment_rss(dat$y, z, b) + length(b) * rho
    ic1 <- new_delete(bp0, objective)
    bp <- ic1$kept
    independent <- function(b) {
        pt <- c(1L, sort(b), T + 1L)
        sum(vapply(seq_len(length(pt) - 1L), function(k) {
            ix <- pt[k]:(pt[k + 1L] - 1L)
            a <- cbind(1, z[ix, , drop = FALSE])
            q <- qr(a, tol = 1e-10)
            stopifnot(q$rank == ncol(a))
            sum(qr.resid(q, dat$y[ix])^2)
        }, numeric(1))) + length(b) * rho
    }
    current <- sort(bp0)
    indpath <- list(current)
    while (length(current)) {
        v <- vapply(seq_along(current), function(j) independent(current[-j]), numeric(1))
        j <- which.min(v)
        if (v[j] > independent(current)) 
            break
        current <- current[-j]
        indpath[[length(indpath) + 1L]] <- current
    }
    stopifnot(identical(as.integer(current), as.integer(bp)), length(indpath) == length(ic1$path))
    for (k in seq_along(ic1$path)) stopifnot(identical(as.integer(indpath[[k]]), as.integer(ic1$path[[k]]$kept)), abs(independent(indpath[[k]]) - 
        ic1$path[[k]]$ic) < 1e-06 + 1e-08 * abs(ic1$path[[k]]$ic))
    prefix <- list(breaks = bp, screen = p$selected, actual = list())
    phase <- "a2 CV"
    a2cv <- reference_cv(dat$y, dat$X, prefix)
    phase <- "IC2"
    fit <- final32(dat$y, dat$X, list(prefix = prefix, stage3 = a2cv))
    list(screen = d, hcv = hc, a1cv = ac, a2cv = a2cv, fit = fit, IC1 = ic1, before = bp0, path = p, rss = rss, ratio = rc, 
        rho = rho)
}

select_joint <- function(y, X, full_screen) {
    n <- length(y)
    outer <- c(fold30(n, 5L), fold30(n, 10L))
    screens <- lapply(outer, function(f) screen30(y[f$train], X[f$train, , drop = FALSE]))
    ds <- vapply(screens, function(s) s$d, integer(1))
    sizes <- vapply(outer, function(f) length(f$train), integer(1))
    ahs <- seq(5, 12, 0.5)
    Chs <- seq(1.5, 2, 0.1)
    a1s <- seq(0.5, 10, 0.5)
    legacy_sizes <- c(n, sizes, unlist(lapply(outer, function(f) vapply(fold30(length(f$train), 5L), function(g) length(g$train), 
        integer(1)))))
    legal <- vapply(ahs, function(a) all(floor(a * legacy_sizes^0.2) > full_screen$d + 1L & 2 * floor(a * legacy_sizes^0.2) <= 
        legacy_sizes) && all(floor(a * sizes^0.2) > ds + 1L), logical(1))
    ahs <- ahs[legal]
    if (!length(ahs)) 
        stop("NO_COMMON_LEGAL_JOINT_GRID")
    hg <- expand.grid(ah = ahs, Ch = Chs)
    grid <- expand.grid(hindex = seq_len(nrow(hg)), a1 = a1s)
    grid$ah <- hg$ah[grid$hindex]
    grid$Ch <- hg$Ch[grid$hindex]
    L <- matrix(Inf, nrow(grid), length(outer))
    Q <- matrix(NA_integer_, nrow(grid), length(outer))
    errors <- matrix("", nrow(grid), length(outer))
    for (k in seq_along(outer)) {
        f <- outer[[k]]
        stopifnot(!length(intersect(f$train, f$validation)), identical(sort(c(f$train, f$validation)), seq_len(n)))
        yy <- y[f$train]
        xx <- X[f$train, , drop = FALSE]
        for (hj in seq_len(nrow(hg))) {
            pp <- tryCatch(make_path(yy, xx, ds[k], hg$ah[hj], hg$Ch[hj]), error = function(e) e)
            ids <- which(grid$hindex == hj)
            if (inherits(pp, "error")) {
                errors[ids, k] <- conditionMessage(pp)
                next
            }
            rss <- path_rss(yy, xx, pp)
            z <- xx[, pp$selected, drop = FALSE]
            memo <- new.env(parent = emptyenv())
            rr <- function(bp) {
                key <- paste0("bp:", paste(sort(bp), collapse = ","))
                if (!exists(key, memo, inherits = FALSE)) 
                  assign(key, new_segment_rss(yy, z, bp), memo)
                get(key, memo)
            }
            for (j in ids) tryCatch({
                rho <- grid$a1[j] * sqrt(length(yy))
                rc <- ratio_count(rss, rho)
                bp <- sort(head(pp$order, rc$q))
                ic <- new_delete(bp, function(b) rr(b) + length(b) * rho)
                pts <- c(1L, ic$kept, length(yy) + 1L)
                regs <- lapply(seq_len(length(pts) - 1L), function(s) {
                  ix <- pts[s]:(pts[s + 1L] - 1L)
                  fit <- new_ols(yy[ix], z[ix, , drop = FALSE])
                  if (!fit$ok) 
                    stop("JOINT_POST_IC1_OLS_FAILED")
                  list(selected = pp$selected, fit = fit)
                })
                fit <- list(breaks = ic$kept, regimes = regs)
                prediction <- acc_predict(fit, X[f$validation, , drop = FALSE], f$train, f$validation)
                loss <- mean((y[f$validation] - prediction)^2)
                stopifnot(is.finite(loss))
                L[j, k] <- loss
                Q[j, k] <- length(ic$kept)
            }, error = function(e) {
                errors[j, k] <<- conditionMessage(e)
            })
        }
    }
    good <- which(rowSums(is.finite(L)) == length(outer))
    if (!length(good)) 
        stop("NO_VALID_JOINT_CANDIDATE")
    scores <- rowMeans(L)
    best <- good[order(scores[good], grid$ah[good], grid$Ch[good], grid$a1[good])[1]]
    tolerance <- sd(L[best, ])/sqrt(ncol(L))
    eligible <- good[scores[good] <= scores[best] + tolerance]
    complexity <- rowMeans(Q)
    j <- eligible[order(complexity[eligible], scores[eligible], grid$ah[eligible], grid$Ch[eligible], grid$a1[eligible])[1]]
    list(ah = grid$ah[j], Ch = grid$Ch[j], a1 = grid$a1[j], grid = grid, scores = scores, loss = L, fold_q = Q, complexity = complexity, 
        errors = errors, selected = j, min_loss_index = best, tolerance = tolerance, eligible = eligible, outer = outer, 
        training_screens = screens, training_d = ds)
}

r06_path <- function(f, n, p) {
    B <- matrix(0, n, p)
    intercepts <- numeric(n)
    pts <- c(1L, f$breaks, n + 1L)
    for (k in seq_along(f$regimes)) {
        r <- f$regimes[[k]]
        ix <- seq.int(pts[k], pts[k + 1] - 1L)
        if (length(r$selected)) 
            B[ix, r$selected] <- matrix(rep(r$fit$beta, each = length(ix)), nrow = length(ix))
        intercepts[ix] <- r$fit$intercept
    }
    list(path = B, intercepts = intercepts, breaks = f$breaks, screen = f$screen)
}

metrics_common <- function(d, f) {
    n <- length(d$y)
    B <- f$path
    stopifnot(identical(dim(B), dim(d$truth)), length(f$intercepts) == n, all(is.finite(B)), all(is.finite(f$intercepts)))
    br <- as.integer(f$breaks)
    stopifnot(identical(br, sort(unique(br))), all(br > 1L & br <= n))
    S <- B != 0
    tr <- d$truth != 0
    u <- which(colSums(S) > 0)
    U <- which(colSums(tr) > 0)
    fp <- rowSums(S & !tr)
    fn <- rowSums(tr & !S)
    sz <- rowSums(S)
    hd <- if (!length(br) && !length(d$breaks)) 
        0
    else if (!length(br) || !length(d$breaks)) 
        Inf
    else max(c(apply(abs(outer(br, d$breaks, "-")), 1, min), apply(abs(outer(br, d$breaks, "-")), 2, min)))
    pc <- length(br) == length(d$breaks)
    cr <- NA_real_
    if (pc) {
        pts <- c(1L, br, n + 1L)
        tt <- c(1L, d$breaks)
        ss <- 0
        for (k in seq_len(length(pts) - 1L)) {
            sel <- which(B[pts[k], ] != 0)
            ss <- ss + sum((B[pts[k], sel] - d$truth[tt[k], sel])^2)
        }
        cr <- sqrt(ss/length(tt))
    }
    c(screen_CR = if (is.null(f$screen)) NA_real_ else mean(U %in% f$screen), final_SSP = as.numeric(all(U %in% u)), MSS = length(u), 
        FP = mean(fp), FN = mean(fn), FDP = mean(fp/pmax(1, sz)), ESR = mean(rowSums(S != tr) == 0), PCE = as.numeric(pc), 
        joint_date5 = as.numeric(pc && hd <= 5), break_count = length(br), HD = hd, HD100 = hd * 100/n, full_MSE = mean(rowSums((B - 
            d$truth)^2)), intercept_MSE = mean((f$intercepts - d$intercept)^2), mean_prediction_MSE = mean((f$intercepts + 
            rowSums(d$X * B) - d$intercept - rowSums(d$X * d$truth))^2), conditional_RMSE = cr)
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
    full <- strucchange::breakpoints(y ~ ., data = panel, h = minimum, breaks = floor(n/minimum) - 1L)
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

