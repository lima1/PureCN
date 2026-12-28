context("annotateTargets")
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(org.Hs.eg.db)
library(GenomeInfoDb)

test_that("KIF1B is correctly annotated with NCBI chromosome names", {
    # the TxDb uses UCSC names, so this also tests the naming style conversion
    x <- head(readCoverageFile(system.file("extdata", "example_normal.txt.gz",
        package = "PureCN")), 100)
    seqlevelsStyle(x) <- "Ensembl"
    x <- annotateTargets(x, TxDb.Hsapiens.UCSC.hg19.knownGene,
        org.Hs.eg.db)
    expect_equal(x$Gene[67], "KIF1B")
    expect_true("NCBI" %in% seqlevelsStyle(x))
})
