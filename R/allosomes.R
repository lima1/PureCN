# Copy number of sex chromosomes in male samples.
#
# Purity and ploidy are fitted using autosomes (and chrX in female samples)
# only. In male samples, chrX and chrY are not diploid and are excluded from
# the fit. After the fit, we use purity and ploidy to calculate absolute copy
# numbers for allosome segments from their log-ratios.
#
# For a segment with tumor copy number C, normal copy number N (1 for chrX and
# chrY in males outside the pseudoautosomal regions, 2 inside) and reference
# copy number Nref (the copy number of the coverage normalization reference),
# the expected ratio is
#
#   R = 2 / Nref * (p * C + N * (1 - p)) / (p * tau + 2 * (1 - p))
#
# with purity p and tumor ploidy tau. This function inverts that formula.

.calcAllosomeCopyNumber <- function(log.ratio, purity, ploidy, N, N.ref,
    log.ratio.offset = 0) {
    R <- 2^(log.ratio + log.ratio.offset)
    D <- purity * ploidy + 2 * (1 - purity)
    (R * D * N.ref / 2 - N * (1 - purity)) / purity
}

# Pseudoautosomal regions. Coordinates from the GRC, as listed by Ensembl and
# UCSC.
.getPARs <- function(genome, style = NULL) {
    if (is.null(genome)) return(NULL)
    pars <- list(
        hg19 = GRanges(c("chrX", "chrX", "chrY", "chrY"),
            IRanges(start = c(60001, 154931044, 10001, 59034050),
                    end = c(2699520, 155260560, 2649520, 59363566))),
        hg38 = GRanges(c("chrX", "chrX", "chrY", "chrY"),
            IRanges(start = c(10001, 155701383, 10001, 56887903),
                    end = c(2781479, 156030895, 2781479, 57217415)))
    )
    genome <- switch(genome, GRCh37 = "hg19", GRCh38 = "hg38", genome)
    if (!genome %in% names(pars)) return(NULL)
    gr <- pars[[genome]]
    if (!is.null(style)) seqlevelsStyle(gr) <- style[1]
    gr
}

# Sex of the coverage normalization reference. With a matched normal, this
# is the sex of the normal. With a pool of normals, calculateTangentNormal
# returns a pseudo-normal (tumor / ratio), so its coverage reflects the sex
# of the normals used for normalization.
.getSexReference <- function(sex, normal, tumor, has.normal) {
    if (!identical(sex, "M")) return(NA)
    if (!has.normal) {
        flog.info("No normal coverage provided. Assuming sex-matched reference for allosomes.")
        return(sex)
    }
    sex.ref <- suppressWarnings(getSexFromCoverage(normal))
    if (is.na(sex.ref)) {
        flog.warn("Cannot determine sex of reference. Skipping allosome copy number.")
    }
    sex.ref
}

# Segments the allosome log-ratios of male samples. Pseudoautosomal regions
# are segmented separately because their expected copy number differs.
.segmentAllosomes <- function(tumorAllosome, sex, sex.reference, genome,
    chr.hash, sampleid, alpha = 0.005, min.intervals = 3) {
    if (!identical(sex, "M") || is.na(sex.reference) ||
        is.null(tumorAllosome) || !length(tumorAllosome)) {
        return(NULL)
    }
    x <- tumorAllosome[is.finite(tumorAllosome$log.ratio)]
    if (!length(x)) return(NULL)
    x <- sort(x)
    sex.chr <- .getSexChr(seqlevels(x))
    pars <- .getPARs(genome, .getSeqlevelsStyle(x))
    if (is.null(pars)) {
        flog.warn("No pseudoautosomal region coordinates for genome %s. %s",
            if (is.null(genome)) "NULL" else genome,
            "Treating all allosome intervals as haploid.")
        is.par <- rep(FALSE, length(x))
    } else {
        is.par <- overlapsAny(x, pars)
    }
    chr <- as.character(seqnames(x))
    # pseudoautosomal reads usually map to chrX, so ignore chrY PARs
    keep <- !(chr == sex.chr[2] & is.par)
    # with a female reference, chrY has no meaningful log-ratio
    if (sex.reference == "F") {
        keep <- keep & chr != sex.chr[2]
    }
    x <- x[keep]
    is.par <- is.par[keep]
    chr <- chr[keep]
    if (!length(x)) return(NULL)

    N <- ifelse(is.par, 2, 1)
    N.ref <- if (sex.reference == "M") N else rep(2, length(x))

    # contiguous blocks of the same chromosome and region
    block <- paste(chr, is.par)
    block.id <- cumsum(c(TRUE, block[-1] != block[-length(block)]))

    seg <- lapply(split(seq_along(x), block.id), function(idx) {
        if (length(idx) < min.intervals) return(NULL)
        lr <- x$log.ratio[idx]
        pos <- floor((start(x)[idx] + end(x)[idx]) / 2)
        cna <- CNA(lr, rep(1, length(idx)), pos, data.type = "logratio",
            sampleid = sampleid)
        s <- segment(cna, alpha = alpha, verbose = 0)
        rows <- s$segRows
        data.frame(
            ID = sampleid,
            chrom = .strip.chr.name(chr[idx[rows$startRow]], chr.hash),
            loc.start = start(x)[idx[rows$startRow]],
            loc.end = end(x)[idx[rows$endRow]],
            num.mark = rows$endRow - rows$startRow + 1,
            seg.mean = s$output$seg.mean,
            N = N[idx[rows$startRow]],
            N.ref = N.ref[idx[rows$startRow]]
        )
    })
    seg <- do.call(rbind, seg)
    if (is.null(seg) || !nrow(seg)) return(NULL)
    seg$size <- .getSegSizes(seg)
    rownames(seg) <- NULL
    flog.info("Found %i allosome segments in male sample (reference sex: %s).",
        nrow(seg), sex.reference)
    seg
}

# Adds copy numbers to allosome segments, given a purity/ploidy solution.
.getAllosomeSegments <- function(seg.allosome, purity, ploidy,
    log.ratio.offset, max.copy.number) {
    if (is.null(seg.allosome)) return(NULL)
    C.raw <- .calcAllosomeCopyNumber(seg.allosome$seg.mean, purity, ploidy,
        seg.allosome$N, seg.allosome$N.ref, log.ratio.offset)
    seg.allosome$C.raw <- C.raw
    seg.allosome$C <- pmin(pmax(round(C.raw), 0), max.copy.number)
    seg.allosome
}

# Gene-level calls for allosome segments, appended to the autosome calls.
.addAllosomeGeneCalls <- function(gene.calls, seg.allosome, tumorAllosome,
    seg.id.offset, chr.hash) {
    if (is.null(seg.allosome) || !is(gene.calls, "data.frame")) {
        return(gene.calls)
    }
    seg <- seg.allosome
    seg$weight.flagged <- FALSE
    allo.calls <- .getGeneCalls(seg, tumorAllosome, tumorAllosome$log.ratio,
        fun.focal = function(seg) rep(FALSE, nrow(seg)), args.focal = list(),
        chr.hash = chr.hash)
    if (!is(allo.calls, "data.frame") || !nrow(allo.calls)) {
        return(gene.calls)
    }
    for (col in c("seg.id", ".min.segid", ".max.segid")) {
        allo.calls[[col]] <- allo.calls[[col]] + seg.id.offset
    }
    idx <- rownames(allo.calls) %in% rownames(gene.calls)
    if (any(idx)) {
        rownames(allo.calls)[idx] <- paste(rownames(allo.calls)[idx],
            allo.calls$chr[idx], sep = "__")
    }
    rbind(gene.calls, allo.calls[, colnames(gene.calls)])
}
