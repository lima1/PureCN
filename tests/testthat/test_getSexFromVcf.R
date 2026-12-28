context("getSexFromVcf")

vcf.file <- system.file("extdata", "example.vcf.gz", package = "PureCN")
vcf <- readVcf(vcf.file, "hg19")

test_that("Example data is called correctly", {
    # example has no variants on chrX
    expect_true(is.na(getSexFromVcf(vcf)))
    vcfs <- vcf[info(vcf)$SOMATIC]
    expect_true(is.na(getSexFromVcf(vcfs, "LIB-02240e4")))
})

test_that("Sex is called from chrX zygosity", {
    # move the chr2 variants to chrX
    x <- vcf
    sl <- seqlevels(x)
    sl[sl == "chrX"] <- "chrXold"
    seqlevels(x) <- sl
    sl[sl == "chr2"] <- "chrX"
    seqlevels(x) <- sl
    idx <- as.logical(seqnames(x) == "chrX")
    expect_equal(sum(idx), 16)

    fa <- geno(x)$FA
    fa[idx, ] <- 1
    geno(x)$FA <- fa
    expect_equal(getSexFromVcf(x), "M")
    # heterozygous chrX, but homozygous autosomal variants
    fa[idx, ] <- 0.5
    fa[which(!idx)[1:20], ] <- 1
    geno(x)$FA <- fa
    expect_equal(getSexFromVcf(x), "F")
    # no homozygous variants at all: cannot tell
    fa[] <- 0.5
    geno(x)$FA <- fa
    expect_true(is.na(getSexFromVcf(x)))
})
