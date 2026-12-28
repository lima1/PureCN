context("allosomes")

test_that("Allosome copy number formula inverts the expected ratio", {
    for (p in c(0.3, 0.7, 0.95)) for (tau in c(1.8, 3.2))
    for (N in 1:2) for (N.ref in unique(c(N, 2))) for (C in 0:4) {
        R <- 2 / N.ref * (p * C + N * (1 - p)) / (p * tau + 2 * (1 - p))
        expect_equal(PureCN:::.calcAllosomeCopyNumber(log2(R), p, tau,
            N, N.ref), C)
    }
})

test_that("High-level allosome amplifications are not capped", {
    x <- PureCN:::.roundAllosomeCopyNumber(c(-0.3, 1.2, 7.4, 8.4, 8.6, 11.7, NA), 0:7)
    expect_equal(x$C, c(0, 1, 7, 7, 8.6, 11.7, NA))
    expect_equal(x$subclonal, c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE))
})

test_that("Pseudoautosomal regions are available for hg19 and hg38", {
    data(pars)
    expect_equal(names(pars), c("hg19", "hg38"))
    expect_equal(start(PureCN:::.getPARPositions(NULL, "hg19"))[1], 60001)
    expect_equal(start(PureCN:::.getPARPositions(NULL, "GRCh38"))[2], 155701383)
    expect_equal(as.character(seqnames(PureCN:::.getPARPositions(NULL, "hg19",
        "NCBI"))), c("X", "X", "Y", "Y"))
    expect_null(PureCN:::.getPARPositions(NULL, "mm10"))
    expect_null(PureCN:::.getPARPositions(NULL, NULL))
    # provided positions take precedence, as for centromeres
    my.pars <- GRanges("chrX", IRanges(1, 1000))
    expect_identical(PureCN:::.getPARPositions(my.pars, "hg19"), my.pars)
})

# Example data with synthetic chrX and chrY intervals of a male sample
.createMaleExample <- function() {
    ext <- function(f) system.file("extdata", f, package = "PureCN")
    normal <- readCoverageFile(ext("example_normal.txt.gz"))
    tumor <- readCoverageFile(ext("example_tumor.txt.gz"))
    intervals <- read.delim(ext("example_intervals.txt"), as.is = TRUE)
    mk <- function(chr, start, n, gene) data.frame(chr = chr,
        start = start + (seq_len(n) - 1) * 20000, width = 150, gene = gene)
    allo <- rbind(mk("chrX", 300000, 12, "PARGENE"),
                  mk("chrX", 20e6, 40, "XGENE1"),
                  mk("chrX", 50e6, 20, "XGENE0"),
                  mk("chrX", 100e6, 20, "XGENE3"),
                  mk("chrX", 130e6, 20, "XGENE12"),
                  mk("chrY", 15e6, 25, "YGENE1"))
    allo$target <- sprintf("%s:%i-%i", allo$chr, allo$start,
        allo$start + allo$width - 1)
    allo$N <- ifelse(allo$gene == "PARGENE", 2, 1)
    write_cov <- function(x, f) {
        cov <- median(x$average.coverage, na.rm = TRUE) * allo$N / 2
        write.table(data.frame(Target = c(as.character(x), allo$target),
            total_coverage = c(x$coverage, cov * allo$width),
            average_coverage = c(x$average.coverage, cov),
            on_target = TRUE), f, sep = "\t", quote = FALSE, row.names = FALSE)
    }
    files <- list(normal = tempfile(fileext = ".txt"),
        tumor = tempfile(fileext = ".txt"),
        intervals = tempfile(fileext = ".txt"))
    write_cov(normal, files$normal)
    write_cov(tumor, files$tumor)
    write.table(rbind(intervals, data.frame(Target = allo$target,
        gc_bias = 0.5, mappability = 1, reptiming = 50, Gene = allo$gene,
        on_target = TRUE)), files$intervals, sep = "\t", quote = FALSE,
        row.names = FALSE)
    list(files = files, allo = allo)
}

test_that("Copy number of allosomes in male samples is calculated", {
    data(purecn.example.output)
    ex <- .createMaleExample()
    target.C <- c(PARGENE = 2, XGENE1 = 1, XGENE0 = 0, XGENE3 = 3,
        XGENE12 = 12, YGENE1 = 1)
    allo <- ex$allo
    allo$C <- target.C[allo$gene]

    tumor <- readCoverageFile(ex$files$tumor)
    log.ratio <- calculateLogRatio(readCoverageFile(ex$files$normal), tumor)
    idx <- match(allo$target, as.character(tumor))
    .run <- function(log.ratio, normal = ex$files$normal,
        tumor = ex$files$tumor, ...) {
        set.seed(123)
        runAbsoluteCN(normal.coverage.file = normal,
            tumor.coverage.file = tumor, log.ratio = log.ratio,
            interval.file = ex$files$intervals,
            candidates = purecn.example.output$candidates, genome = "hg19",
            test.purity = seq(0.4, 0.7, by = 0.05), min.ploidy = 1.5,
            max.ploidy = 2.4, max.candidate.solutions = 1, plot.cnv = FALSE,
            ...)
    }
    # reference: the same data without any allosome intervals
    ext <- function(f) system.file("extdata", f, package = "PureCN")
    ret0 <- .run(log.ratio[-idx], normal = ext("example_normal.txt.gz"),
        tumor = ext("example_tumor.txt.gz"))
    s0 <- ret0$results[[1]]

    # first pass: allosomes do not change purity and ploidy
    log.ratio[idx] <- 0
    ret <- .run(log.ratio)
    expect_equal(ret$input$sex, "M")
    expect_equal(ret$input$sex.reference, "M")
    s <- ret$results[[1]]
    expect_equal(s$purity, s0$purity)
    expect_equal(s$ploidy, s0$ploidy)

    # second pass: log-ratios expected for the fitted purity and ploidy
    D <- s$purity * s$ploidy + 2 * (1 - s$purity)
    R <- (s$purity * allo$C + allo$N * (1 - s$purity)) / D * 2 / allo$N
    set.seed(1)
    log.ratio[idx] <- log2(R) - mean(s$log.ratio.offset) +
        rnorm(nrow(allo), sd = 0.05)
    ret2 <- .run(log.ratio)
    s2 <- ret2$results[[1]]
    expect_equal(s2$purity, s0$purity)
    expect_equal(s2$ploidy, s0$ploidy)

    # allosome segments are appended, all per-segment data are aligned
    n0 <- nrow(s0$seg)
    expect_equal(nrow(s2$seg), n0 + 6)
    expect_equal(s2$seg$N, c(rep(2, n0), 2, 1, 1, 1, 1, 1))
    expect_equal(s2$seg$C[seq_len(n0)], s0$seg$C)
    expect_equal(length(s2$ML.C), nrow(s2$seg))
    expect_equal(nrow(s2$C.posterior), nrow(s2$seg))
    expect_equal(nrow(s2$C.likelihood), nrow(s2$seg))
    expect_equal(length(s2$log.ratio.offset), nrow(s2$seg))
    int.C <- setdiff(names(target.C), "XGENE12")
    expect_equal(s2$gene.calls[int.C, "C"], as.vector(target.C[int.C]))
    # high-level amplification: not capped at max(test.num.copy) = 7
    expect_equal(s2$gene.calls["XGENE12", "C"], 12, tolerance = 0.05)
    expect_equal(s2$ML.Subclonal[n0 + seq_len(6)],
        c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))
    expect_true(all(s2$gene.calls[names(target.C), "seg.id"] > n0))
    expect_equal(s2$gene.calls[rownames(s0$gene.calls), "C"], s0$gene.calls$C)
    calls <- callAlterations(ret2, all.genes = TRUE)
    expect_equal(calls["XGENE0", "type"], "DELETION")
    expect_equal(calls["XGENE12", "type"], "AMPLIFICATION")
    expect_true(all(c("chrX", "chrY") %in%
        as.character(seqnames(ret2$input$log.ratio))))
    expect_null(ret2$input$allosome)
    data(pars)
    expect_identical(ranges(ret2$input$pars), ranges(pars$hg19))

    # provided pseudoautosomal regions are used; none makes PARGENE haploid
    ret3 <- .run(log.ratio, pars = GRanges())
    expect_equal(length(ret3$input$pars), 0)
    s3 <- ret3$results[[1]]
    expect_equal(s3$purity, s2$purity)
    expect_equal(s3$seg$N[n0 + 1], 1)

    # downstream functions handle the allosome segments
    expect_silent(plotAbs(ret2, 1, type = "hist"))

    # with a female reference, chrY is skipped
    seg <- PureCN:::.separateAllosomeSegments(s2$seg[, 1:6], "M", "F",
        tumor, log.ratio, ret2$input$pars, ret2$input$chr.hash)
    expect_true(all(seg$allosome$N.ref == 2))
    expect_false(any(seg$allosome$chrom == 24))
    # nothing to do for female samples or unknown reference
    expect_null(PureCN:::.separateAllosomeSegments(s2$seg[, 1:6], "F", NA,
        tumor, log.ratio, ret2$input$pars, ret2$input$chr.hash)$allosome)
    expect_null(PureCN:::.separateAllosomeSegments(s2$seg[, 1:6], "M", NA,
        tumor, log.ratio, ret2$input$pars, ret2$input$chr.hash)$allosome)
})
