context("segmentNoise")

# log-ratios with long-range noise: window means vary with sd sigma.L
.simulateLogRatios <- function(n, sd, sigma.L, k = 100) {
    nw <- ceiling(n / k)
    head(rnorm(n, sd = sd) + rep(rnorm(nw, sd = sigma.L), each = k), n)
}

test_that("excess variance of window means is estimated", {
    set.seed(1)
    lrs <- lapply(1:20, function(i) rnorm(5000, sd = 0.2))
    ev <- PureCN:::.windowExcessVariance(lrs, 100)
    expect_lt(abs(ev[["excess"]]), 0.0005)
    expect_equal(ev[["n.windows"]], 1000)
    lrs <- lapply(1:20, function(i) .simulateLogRatios(5000, 0.2, 0.05))
    ev <- PureCN:::.windowExcessVariance(lrs, 100)
    expect_equal(sqrt(ev[["excess"]]), 0.05, tolerance = 0.2)
    # too short
    ev <- PureCN:::.windowExcessVariance(list(1:5), 100)
    expect_true(is.na(ev[["excess"]]))
    expect_equal(ev[["n.windows"]], 0)
})

test_that("short- and long-range noise components are recovered", {
    k <- c(10, 25, 50, 100, 200, 400, 1000)
    excess <- 0.08^2 / k + 0.01^2
    fit <- PureCN:::.fitNoiseComponents(k, excess, rep(100, length(k)))
    expect_equal(fit[["tau"]], 0.08, tolerance = 1e-6)
    expect_equal(fit[["sigma.L"]], 0.01, tolerance = 1e-6)
    expect_null(PureCN:::.fitNoiseComponents(k, excess, rep(1, length(k))))
})

test_that("tumor long-range noise is estimated within segments", {
    set.seed(2)
    # segments with different means; the offsets must not inflate the estimate
    exon.lrs <- lapply(1:50, function(i) .simulateLogRatios(2000, 0.2, 0.03,
        k = 200) + rnorm(1, sd = 0.5))
    est <- PureCN:::.estimateTumorSegmentNoise(exon.lrs, tau = 0)
    expect_equal(est$sigma.L, 0.03, tolerance = 0.25)
    expect_equal(est$k, 200)
    # small panel: falls back to smaller windows
    exon.lrs <- lapply(1:50, function(i) rnorm(120, sd = 0.2))
    est <- PureCN:::.estimateTumorSegmentNoise(exon.lrs, tau = 0)
    expect_equal(est$k, 50)
    expect_null(PureCN:::.estimateTumorSegmentNoise(list(rnorm(30)), tau = 0))
})

test_that("noise sources are combined as documented", {
    set.seed(3)
    exon.lrs <- lapply(1:50, function(i) .simulateLogRatios(2000, 0.2, 0.04,
        k = 200))
    n <- PureCN:::.getSegmentNoise(exon.lrs)
    expect_equal(n$tau, 0.08)
    expect_equal(n$tau.source, "default")
    expect_equal(n$sigma.L.source, "tumor")
    expect_gt(n$sigma.L, 0.03)
    # clean tumor: the default is the minimum
    exon.lrs <- lapply(1:50, function(i) rnorm(2000, sd = 0.2))
    n <- PureCN:::.getSegmentNoise(exon.lrs)
    expect_equal(n$sigma.L, 0.015)
    expect_equal(n$sigma.L.source, "default")
    # user provided value wins
    n <- PureCN:::.getSegmentNoise(exon.lrs, segment.logr.sdev = 0.01)
    expect_equal(n$tau, 0.08)
    expect_equal(n$sigma.L, 0.01)
    expect_equal(n$sigma.L.source, "user")
    # normalDB estimates are shrunk towards the defaults
    db <- list(tau = 0.12, sigma.L = 0.03, n.normals = 5)
    n <- PureCN:::.getSegmentNoise(exon.lrs, db)
    expect_equal(n$tau.source, "normalDB")
    expect_equal(n$tau, sqrt((0.08^2 + 0.12^2) / 2))
    expect_equal(n$sigma.L, sqrt((0.015^2 + 0.03^2) / 2))
    expect_equal(n$sigma.L.source, "normalDB")
    # no tumor estimate from segmented input
    n <- PureCN:::.getSegmentNoise(exon.lrs, use.tumor = FALSE)
    expect_true(is.na(n$sigma.L.tumor))
})

test_that("segment likelihood matches the interval likelihood without extra noise", {
    set.seed(4)
    lr <- rnorm(200, mean = 0.3, sd = 0.2)
    noise <- PureCN:::.getNoiseModel(0, 0, 0:7, w = 0.2)
    ll <- PureCN:::.calcLlikSegmentClonal(lr, 0.2, 0.7, 3, 2, noise)
    expected <- sum(dnorm(lr, log2((0.7 * 3 + 0.3 * 2) / 2), 0.2, log = TRUE)) +
        log(0.8 / 8)
    expect_equal(ll, expected)
    expect_equal(PureCN:::.calcLlikSegmentClonal(numeric(0), 0.2, 0.7, 3, 2,
        noise), 0)
})

test_that("sub-clonal state wins only for long segments between integer levels", {
    set.seed(5)
    noise <- PureCN:::.getNoiseModel(0.08, 0.015, 0:7, w = 0.1)
    p <- 0.8; D <- 2
    llikStates <- function(lr) {
        c(vapply(0:7, function(Ci) PureCN:::.calcLlikSegmentClonal(lr, 0.2,
            p, Ci, D, noise), double(1)),
          sub = PureCN:::.calcLlikSegmentSubClonal(lr, 0.2, p, D, noise))
    }
    # copy number 1.5, long segment
    mu <- log2((p * 1.5 + 2 * (1 - p)) / D)
    expect_equal(names(which.max(llikStates(rnorm(3000, mu, 0.2)))), "sub")
    # same mean, 2 intervals: too noisy to distinguish from integer states
    expect_false(names(which.max(llikStates(mu + c(-0.1, 0.1)))) == "sub")
    # integer copy number 3
    mu <- log2((p * 3 + 2 * (1 - p)) / D)
    expect_equal(unname(which.max(llikStates(rnorm(3000, mu, 0.2)))), 4)
    # outside the uniform range the likelihood stays finite
    expect_true(is.finite(PureCN:::.calcLlikSegmentSubClonal(rep(3, 10), 0.2,
        p, D, noise)))
    expect_true(is.finite(PureCN:::.calcLlikSegmentSubClonal(rep(-6, 10), 0.2,
        p, D, noise)))
})

test_that("sub-clonal prior is updated and capped", {
    C.likelihood <- cbind(matrix(1, nrow = 10, ncol = 8), c(rep(1e6, 5),
        rep(0, 5)))
    li <- rep(1, 10)
    w <- PureCN:::.updateSubclonalPrior(C.likelihood, li, max.non.clonal = 0.8)
    expect_equal(w, (0.5 * 10 + 1) / (10 + 20), tolerance = 1e-4)
    w <- PureCN:::.updateSubclonalPrior(C.likelihood, li, max.non.clonal = 0.1)
    expect_equal(w, 0.1)
    expect_equal(PureCN:::.initSubclonalPrior(), 0.05)
})

test_that("normalDB noise is estimated by cross-validation", {
    normal.coverage.file <- system.file("extdata", "example_normal.txt.gz",
        package = "PureCN")
    n <- readCoverageFile(normal.coverage.file)
    set.seed(6)
    files <- vapply(1:5, function(i) {
        x <- n
        x$counts <- rpois(length(x), x$counts * exp(rnorm(1, sd = 0.1)))
        x$coverage <- x$counts * 100
        x$average.coverage <- x$coverage / width(x)
        f <- tempfile(fileext = "_coverage.txt")
        PureCN:::.writeCoverage(x, f)
        f
    }, character(1))
    normalDB <- createNormalDatabase(files)
    expect_equal(normalDB$version, 9)
    expect_false(is.null(normalDB$noise))
    expect_equal(normalDB$noise$n.folds, 5)
    expect_equal(normalDB$noise$n.normals, nrow(normalDB$noise$per.normal))
    expect_true(normalDB$noise$sigma.L >= 0 && normalDB$noise$tau >= 0)
    normalDB <- createNormalDatabase(files[1:3])
    expect_null(normalDB$noise)
    normalDB <- createNormalDatabase(files, estimate.noise = FALSE)
    expect_null(normalDB$noise)
    unlink(files)
})

test_that("Solutions are kept when all exceed max.non.clonal", {
    data(purecn.example.output)
    normal.coverage.file <- system.file("extdata", "example_normal.txt.gz",
        package = "PureCN")
    tumor.coverage.file <- system.file("extdata", "example_tumor.txt.gz",
        package = "PureCN")
    vcf.file <- system.file("extdata", "example.vcf.gz", package = "PureCN")
    expect_message(ret <- runAbsoluteCN(
        normal.coverage.file = normal.coverage.file,
        tumor.coverage.file = tumor.coverage.file, vcf.file = vcf.file,
        candidates = purecn.example.output$candidates, genome = "hg19",
        max.non.clonal = 0.005, max.candidate.solutions = 2,
        test.purity = seq(0.3, 0.7, by = 0.05), min.ploidy = 1.5,
        max.ploidy = 2.4), "exceed max.non.clonal")
    expect_gt(length(ret$results), 0)
    expect_true(all(vapply(ret$results, function(x)
        x$fraction.subclonal > 0.005, logical(1))))
    expect_match(ret$results[[1]]$flag_comment, "POLYGENOMIC")
})
