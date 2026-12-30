# Noise model of segment log-ratios.
#
# The variance of a segment mean of n intervals is modeled as
#   (sd^2 + tau^2) / n + sigma.L^2
# with sd the interval standard deviation, tau short-range noise of
# neighboring intervals not reflected in sd and sigma.L long-range noise
# (waviness) that does not average out. tau and sigma.L are estimated in the
# normal database by cross-validation (.estimateNormalDBNoise). sigma.L is
# also estimated in the tumor from windows within segments, which have
# constant copy number by definition, so sub-clonal events do not inflate it.

.noiseDefaults <- list(
    tau = 0.08,          # default short-range noise
    sigma.L = 0.015,     # default and minimum long-range noise
    nu.normals = 5,      # weight of the defaults, in number of normals
    nu.windows = 50,     # weight of the default, in number of tumor windows
    min.windows = 50,    # windows wanted for a tumor estimate
    ks = c(10, 25, 50, 100, 200, 400, 1000)
)

# prior probability of the sub-clonal state, Beta(a, b) prior
.initSubclonalPrior <- function(a = 1, b = 19) {
    a / (a + b)
}

# EM update of the prior probability of the sub-clonal state from the
# (unnormalized) state likelihoods of all segments, capped at max.non.clonal
.updateSubclonalPrior <- function(C.likelihood, li, max.non.clonal, a = 1,
    b = 19) {
    p.sub <- C.likelihood[, ncol(C.likelihood)] / rowSums(C.likelihood)
    idx <- is.finite(p.sub) & is.finite(li) & li > 0
    if (!sum(idx)) return(.initSubclonalPrior(a, b))
    n <- sum(idx)
    f <- sum(li[idx] * p.sub[idx]) / sum(li[idx])
    min(max.non.clonal, (f * n + a) / (n + a + b))
}

# Excess variance of means of windows of k consecutive intervals beyond the
# expected k^-1 sd^2. lrs is a list of log-ratio vectors (chromosomes or
# segments); center = TRUE subtracts the mean of each vector first (segments),
# otherwise log-ratios are expected to be centered around 0 (normals).
.windowExcessVariance <- function(lrs, k, center = FALSE) {
    w <- lapply(lrs, function(x) {
        x <- x[is.finite(x)]
        nw <- length(x) %/% k
        if (nw < 1 || (center && nw < 2)) return(NULL)
        if (center) x <- x - mean(x)
        x <- matrix(x[seq_len(nw * k)], nrow = k)
        cbind(colMeans(x), apply(x, 2, var))
    })
    w <- do.call(rbind, w)
    if (is.null(w) || nrow(w) < 2) {
        return(c(excess = NA_real_, n.windows = 0))
    }
    c(excess = mad(w[, 1], center = 0)^2 - median(w[, 2]) / k,
      n.windows = nrow(w))
}

# Fits excess = tau^2 / k + sigma.L^2 over window sizes k, weighted by the
# number of windows
.fitNoiseComponents <- function(k, excess, n.windows) {
    idx <- is.finite(excess) & n.windows >= 10
    if (sum(idx) < 2) return(NULL)
    fit <- lm.wfit(cbind(1, 1 / k[idx]), excess[idx], w = n.windows[idx])
    co <- fit$coefficients
    c(tau = sqrt(max(0, co[2])), sigma.L = sqrt(max(0, co[1])))
}

# Long-range noise sigma.L of a tumor from windows within segments. Uses the
# largest window size with at least min.windows windows.
.estimateTumorSegmentNoise <- function(exon.lrs, tau,
    ks = c(200, 100, 50, 25), min.windows = .noiseDefaults$min.windows) {
    for (k in ks) {
        ev <- .windowExcessVariance(exon.lrs, k, center = TRUE)
        if (ev[["n.windows"]] >= min.windows) break
    }
    if (ev[["n.windows"]] < 10) return(NULL)
    list(sigma.L = sqrt(max(0, ev[["excess"]] - tau^2 / k)),
         n.windows = ev[["n.windows"]], k = k)
}

.shrinkNoise <- function(x, n, default, nu) {
    sqrt((nu * default^2 + n * x^2) / (nu + n))
}

# Combines user provided values, normal database and tumor estimates and
# defaults into tau and sigma.L
.getSegmentNoise <- function(exon.lrs, normalDB.noise = NULL,
    segment.logr.sdev = NULL, use.tumor = TRUE, sd.seg = NA,
    min.logr.sdev = NA) {
    d <- .noiseDefaults
    n.normals <- if (is.null(normalDB.noise$n.normals)) 0 else
        normalDB.noise$n.normals
    if (n.normals > 0) {
        tau <- .shrinkNoise(normalDB.noise$tau, n.normals, d$tau, d$nu.normals)
        tau.source <- "normalDB"
    } else {
        tau <- d$tau
        tau.source <- "default"
    }
    ret <- list(tau = tau, tau.source = tau.source, sigma.L.normalDB = NA,
        sigma.L.tumor = NA, n.windows = 0)

    if (!is.null(segment.logr.sdev)) {
        ret$sigma.L <- segment.logr.sdev
        ret$sigma.L.source <- "user"
    } else {
        candidates <- c(default = d$sigma.L)
        if (n.normals > 0) {
            ret$sigma.L.normalDB <- normalDB.noise$sigma.L
            candidates["normalDB"] <- .shrinkNoise(normalDB.noise$sigma.L,
                n.normals, d$sigma.L, d$nu.normals)
        }
        est <- if (use.tumor) .estimateTumorSegmentNoise(exon.lrs, tau)
        if (!is.null(est)) {
            ret$sigma.L.tumor <- est$sigma.L
            ret$n.windows <- est$n.windows
            candidates["tumor"] <- .shrinkNoise(est$sigma.L, est$n.windows,
                d$sigma.L, d$nu.windows)
        }
        ret$sigma.L <- max(candidates)
        ret$sigma.L.source <- names(candidates)[which.max(candidates)]
    }
    flog.info("Log-ratio standard deviation: interval %.3f (minimum %.2f), short-range %.3f (%s), segment %.3f (%s).",
        sd.seg, min.logr.sdev, ret$tau, ret$tau.source, ret$sigma.L,
        ret$sigma.L.source)
    if (is.finite(ret$sigma.L.tumor)) {
        flog.info("Segment log-ratio standard deviation estimated in tumor: %.3f (%i windows).",
            ret$sigma.L.tumor, as.integer(ret$n.windows))
    }
    ret
}

# Cross-validated noise estimates of a normal database: each normal is
# denoised with a database built without it. Leave-one-out for up to 10
# normals, 5-fold up to 100, otherwise 2-fold. build.fun(idx) builds a
# database from the normals idx.
.estimateNormalDBNoise <- function(normals, build.fun, intervals.used,
    ks = .noiseDefaults$ks) {
    n <- length(normals)
    if (n < 4) {
        flog.info("Not enough normals (%i) to estimate segment noise.", n)
        return(NULL)
    }
    n.folds <- if (n <= 10) n else if (n <= 100) 5 else 2
    folds <- rep(seq_len(n.folds), length.out = n)
    flog.info("Estimating segment noise with %s cross-validation...",
        if (n.folds == n) "leave-one-out" else paste0(n.folds, "-fold"))
    chr <- as.character(seqnames(normals[[1]]))
    idx.autosome <- !chr %in% c("chrX", "chrY", "X", "Y", "chrM", "MT", "M")
    per.normal <- lapply(seq_len(n.folds), function(f) {
        idx.test <- which(folds == f)
        db <- build.fun(which(folds != f))
        lapply(idx.test, function(i) {
            lr <- suppressMessages(calculateTangentNormal(normals[[i]],
                db))$log.ratio
            ok <- is.finite(lr) & intervals.used & db$intervals.used &
                idx.autosome
            if (sum(ok) < 100) return(NULL)
            lr <- lr[ok] - median(lr[ok])
            lrs <- split(lr, factor(chr[ok], unique(chr[ok])))
            ev <- vapply(ks, function(k) .windowExcessVariance(lrs, k),
                double(2))
            fit <- .fitNoiseComponents(ks, ev[1, ], ev[2, ])
            if (is.null(fit)) return(NULL)
            c(normal = i, fit, n.windows = sum(ev[2, ]))
        })
    })
    per.normal <- do.call(rbind, unlist(per.normal, recursive = FALSE))
    if (is.null(per.normal) || !nrow(per.normal)) {
        flog.warn("Could not estimate segment noise in normalDB.")
        return(NULL)
    }
    ret <- list(tau = median(per.normal[, "tau"]),
        sigma.L = median(per.normal[, "sigma.L"]),
        n.normals = nrow(per.normal), n.folds = n.folds,
        per.normal = per.normal[order(per.normal[, "normal"]), , drop = FALSE])
    flog.info("Segment noise in normalDB: short-range %.3f, long-range %.3f (%i normals).",
        ret$tau, ret$sigma.L, ret$n.normals)
    ret
}
