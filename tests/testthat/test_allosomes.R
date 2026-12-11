context("allosomes")

test_that("Allosome copy number formula inverts the expected ratio", {
    for (p in c(0.3, 0.7, 0.95)) for (tau in c(1.8, 3.2))
    for (N in 1:2) for (N.ref in unique(c(N, 2))) for (C in 0:4) {
        R <- 2 / N.ref * (p * C + N * (1 - p)) / (p * tau + 2 * (1 - p))
        expect_equal(PureCN:::.calcAllosomeCopyNumber(log2(R), p, tau,
            N, N.ref), C)
    }
})

test_that("Pseudoautosomal regions are available for hg19 and hg38", {
    expect_equal(start(PureCN:::.getPARs("hg19"))[1], 60001)
    expect_equal(start(PureCN:::.getPARs("GRCh38"))[2], 155701383)
    expect_null(PureCN:::.getPARs("mm10"))
    expect_null(PureCN:::.getPARs(NULL))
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
    target.C <- c(PARGENE = 2, XGENE1 = 1, XGENE0 = 0, XGENE3 = 3, YGENE1 = 1)
    allo <- ex$allo
    allo$C <- target.C[allo$gene]

    tumor <- readCoverageFile(ex$files$tumor)
    log.ratio <- calculateLogRatio(readCoverageFile(ex$files$normal), tumor)
    idx <- match(allo$target, as.character(tumor))
    .run <- function(log.ratio, normal = ex$files$normal,
        tumor = ex$files$tumor) {
        set.seed(123)
        runAbsoluteCN(normal.coverage.file = normal,
            tumor.coverage.file = tumor, log.ratio = log.ratio,
            interval.file = ex$files$intervals,
            candidates = purecn.example.output$candidates, genome = "hg19",
            test.purity = seq(0.4, 0.7, by = 0.05), min.ploidy = 1.5,
            max.ploidy = 2.4, max.candidate.solutions = 1, plot.cnv = FALSE)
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
    expect_equal(nrow(s2$seg), n0 + 5)
    expect_equal(s2$seg$N, c(rep(2, n0), 2, 1, 1, 1, 1))
    expect_equal(s2$seg$C[seq_len(n0)], s0$seg$C)
    expect_equal(length(s2$ML.C), nrow(s2$seg))
    expect_equal(nrow(s2$C.posterior), nrow(s2$seg))
    expect_equal(nrow(s2$C.likelihood), nrow(s2$seg))
    expect_equal(length(s2$log.ratio.offset), nrow(s2$seg))
    expect_equal(s2$gene.calls[names(target.C), "C"], as.vector(target.C))
    expect_true(all(s2$gene.calls[names(target.C), "seg.id"] > n0))
    expect_equal(s2$gene.calls[rownames(s0$gene.calls), "C"], s0$gene.calls$C)
    calls <- callAlterations(ret2, all.genes = TRUE)
    expect_equal(calls["XGENE0", "type"], "DELETION")
    expect_true(all(c("chrX", "chrY") %in%
        as.character(seqnames(ret2$input$log.ratio))))
    expect_null(ret2$input$allosome)

    # downstream functions handle the allosome segments
    expect_silent(plotAbs(ret2, 1, type = "hist"))

    # with a female reference, chrY is skipped
    seg <- PureCN:::.separateAllosomeSegments(s2$seg[, 1:6], "M", "F",
        tumor, log.ratio, "hg19", ret2$input$chr.hash)
    expect_true(all(seg$allosome$N.ref == 2))
    expect_false(any(seg$allosome$chrom == 24))
    # nothing to do for female samples or unknown reference
    expect_null(PureCN:::.separateAllosomeSegments(s2$seg[, 1:6], "F", NA,
        tumor, log.ratio, "hg19", ret2$input$chr.hash)$allosome)
    expect_null(PureCN:::.separateAllosomeSegments(s2$seg[, 1:6], "M", NA,
        tumor, log.ratio, "hg19", ret2$input$chr.hash)$allosome)
})
