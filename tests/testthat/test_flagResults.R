context("flagResults")

data(purecn.example.output)
results <- purecn.example.output$results[1:2]

test_that("Global and per-solution flags are set", {
    f <- PureCN:::.flagResults(results, max.logr.sdev = 0.6, logr.sdev = 0.1,
        max.segments = 300, min.gof = 0.8)
    expect_equal(f[[1]]$flag_comment, results[[1]]$flag_comment)
    expect_true(f[[1]]$flag)

    f <- PureCN:::.flagResults(results, max.logr.sdev = 0.6, logr.sdev = 0.7,
        max.segments = 2, min.gof = 0.999, dropout = TRUE, flag = TRUE,
        flag_comment = "CUSTOM")
    for (r in f) {
        expect_true(r$flag)
        comments <- strsplit(r$flag_comment, ";")[[1]]
        expect_true(all(c("NOISY LOG-RATIO", "NOISY SEGMENTATION",
            "HIGH AT- OR GC-DROPOUT", "CUSTOM") %in% comments))
        expect_true(any(grepl("^POOR GOF", comments)))
    }
    expect_identical(PureCN:::.flagResults(list()), list())
})

test_that("Purity and ploidy flags are set", {
    r <- results[[1]]
    r$purity <- 0.2
    r$ploidy <- 5
    r$fraction.subclonal <- 0.5
    r <- PureCN:::.flagResult(r, min.gof = 0, use.somatic.status = TRUE,
        model.homozygous = FALSE)
    comments <- strsplit(r$flag_comment, ";")[[1]]
    expect_true(all(c("LOW PURITY", "RARE KARYOTYPE", "POLYGENOMIC") %in% comments))
    r <- results[[1]]
    r$purity <- 0.95
    r <- PureCN:::.flagResult(r, min.gof = 0, use.somatic.status = FALSE,
        model.homozygous = FALSE)
    expect_true(grepl("HIGH PURITY AND model.homozygous=FALSE", r$flag_comment))
})

test_that("Contamination is estimated from contamination SNVs", {
    chrs <- paste0("chr", 1:5)
    pp <- data.frame(chr = rep(chrs, each = 4),
        GERMLINE.CONTHIGH = 0, GERMLINE.CONTLOW = 1,
        MAPPING.BIAS = 1,
        AR.ADJUSTED = rep(c(0.02, 0.03, 0.04, 0.97), 5))
    # high AR is folded
    expect_equal(PureCN:::.estimateContamination(pp), 0.03)
    pp$GERMLINE.CONTHIGH[pp$AR.ADJUSTED > 0.5] <- 1
    pp$GERMLINE.CONTLOW[pp$AR.ADJUSTED > 0.5] <- 0
    expect_equal(PureCN:::.estimateContamination(pp), 0.03)
    # SNVs with strong mapping bias are ignored
    pp$MAPPING.BIAS[pp$AR.ADJUSTED == 0.04] <- 0.5
    expect_equal(PureCN:::.estimateContamination(pp, max.mapping.bias = 0.8),
        weighted.mean(c(0.03, 0.025), c(5, 10)))
    # not enough chromosomes with evidence
    expect_equal(PureCN:::.estimateContamination(pp[pp$chr == "chr1", ],
        min.fraction.chromosomes = 1.1), 0)
    pp$GERMLINE.CONTLOW <- 0
    pp$GERMLINE.CONTHIGH <- 0
    expect_equal(PureCN:::.estimateContamination(pp), 0)
})
