# Copy number of sex chromosomes in male samples.
#
# Male chrX and chrY intervals are segmented together with all other
# chromosomes, but their segments are set aside before purity and ploidy are
# fitted, so that the fit only uses diploid segments. After the fit, absolute
# copy numbers of these segments are calculated from their log-ratios.
#
# For a segment with tumor copy number C, normal copy number N (1 for chrX and
# chrY in males outside the pseudoautosomal regions, 2 inside) and reference
# copy number Nref (the copy number of the coverage normalization reference),
# the expected ratio is
#
#   R = 2 / Nref * (p * C + N * (1 - p)) / (p * tau + 2 * (1 - p))
#
# with purity p and tumor ploidy tau. .calcAllosomeCopyNumber inverts this.

.calcAllosomeCopyNumber <- function(log.ratio, purity, ploidy, N, N.ref,
    log.ratio.offset = 0) {
    R <- 2^(log.ratio + log.ratio.offset)
    D <- purity * ploidy + 2 * (1 - purity)
    (R * D * N.ref / 2 - N * (1 - purity)) / purity
}

# Pseudoautosomal regions: the provided pars, otherwise the pre-stored
# positions in data(pars), as for centromeres (.getCentromerePositions)
.getPARPositions <- function(pars, genome, style = NULL) {
    if (is.null(pars)) {
        if (is.null(genome)) return(NULL)
        data(pars, envir = environment())
        genome <- switch(genome, GRCh37 = "hg19", GRCh38 = "hg38", genome)
        if (genome %in% names(pars)) {
            pars <- pars[[genome]]
            if (!is.null(style)) seqlevelsStyle(pars) <- style[1]
        } else {
            pars <- NULL
        }
    }
    pars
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
        flog.warn("Cannot determine sex of reference. Ignoring allosomes.")
    }
    sex.ref
}

# TRUE for intervals on chrX or chrY of male samples
.isMaleAllosome <- function(x, sex) {
    if (!identical(sex, "M") || !length(x)) return(rep(FALSE, length(x)))
    as.character(seqnames(x)) %in% .getSexChr(seqlevels(x))
}

# Splits the segments of a male sample into the diploid segments used for
# fitting purity and ploidy and the allosome segments. Allosome segments are
# split at the boundaries of the pseudoautosomal regions, because their
# normal copy number N differs.
.separateAllosomeSegments <- function(seg, sex, sex.reference, tumor,
    log.ratio, pars, chr.hash) {
    ret <- list(seg = seg, allosome = NULL)
    if (!identical(sex, "M") || is.na(sex.reference)) return(ret)
    sex.chr <- .getSexChr(seqlevels(tumor))
    chrom <- .add.chr.name(seg$chrom, chr.hash)
    idx <- chrom %in% sex.chr
    if (!any(idx)) return(ret)
    ret$seg <- seg[!idx, ]
    rownames(ret$seg) <- NULL

    if (is.null(pars)) {
        flog.warn("No pseudoautosomal regions (pars) provided or pre-stored for this genome. %s",
            "Treating all allosome intervals as haploid.")
    }
    x <- tumor
    x$log.ratio <- log.ratio
    x <- x[as.character(seqnames(x)) %in% sex.chr & is.finite(log.ratio)]
    x$is.par <- if (!length(pars)) FALSE else overlapsAny(x, pars)

    seg.allo <- seg[idx, ]
    seg.gr <- GRanges(chrom[idx], IRanges(start = round(seg.allo$loc.start),
        end = seg.allo$loc.end))
    ov <- findOverlaps(x, seg.gr, select = "first")

    pieces <- lapply(seq_len(nrow(seg.allo)), function(i) {
        xi <- x[which(ov == i)]
        n.orig <- length(xi)
        chr <- chrom[idx][i]
        # pseudoautosomal reads usually map to chrX, so ignore chrY PARs.
        # with a female reference, chrY has no meaningful log-ratio.
        if (chr == sex.chr[2]) {
            xi <- xi[!xi$is.par]
            if (sex.reference == "F") return(NULL)
        }
        if (!length(xi)) return(NULL)
        runs <- cumsum(c(TRUE, xi$is.par[-1] != xi$is.par[-length(xi)]))
        do.call(rbind, lapply(split(seq_along(xi), runs), function(j) {
            s <- seg.allo[i, , drop = FALSE]
            if (max(runs) > 1 || length(xi) < n.orig) {
                s$loc.start <- start(xi)[min(j)]
                s$loc.end <- end(xi)[max(j)]
                s$num.mark <- length(j)
                s$seg.mean <- mean(xi$log.ratio[j])
            }
            s$N <- if (xi$is.par[j[1]]) 2 else 1
            s$N.ref <- if (sex.reference == "M") s$N else 2
            s
        }))
    })
    seg.allo <- do.call(rbind, pieces)
    if (is.null(seg.allo) || !nrow(seg.allo)) return(ret)
    rownames(seg.allo) <- NULL
    ret$allosome <- seg.allo
    flog.info("Excluding %i allosome segments of male sample from purity and ploidy estimation (reference sex: %s).",
        nrow(seg.allo), sex.reference)
    ret
}

# Integer copy numbers of allosome segments. As for the other chromosomes in
# runAbsoluteCN, copy numbers more than 1.5 above the largest tested copy
# number are not capped: high-level amplifications keep their non-integer
# optimal copy number and are flagged as sub-clonal.
.roundAllosomeCopyNumber <- function(C.raw, test.num.copy) {
    max.C <- max(test.num.copy)
    high <- !is.na(C.raw) & C.raw > max.C + 1.5
    C <- pmin(pmax(round(C.raw), 0), max.C)
    C[high] <- C.raw[high]
    list(C = C, subclonal = high)
}

# Adds the allosome segments to all solutions, after purity and ploidy were
# fitted, ranked and flagged. Per-segment data are extended accordingly; the
# allosome segments are appended at the end, so segment ids of the diploid
# segments do not change.
.addAllosomeSegments <- function(results, seg.allosome, tumor, log.ratio,
    test.num.copy, chr.hash) {
    if (is.null(seg.allosome)) return(results)
    n <- nrow(seg.allosome)
    lapply(results, function(r) {
        if (is.null(r$seg)) return(r)
        offset <- mean(r$log.ratio.offset)
        C.raw <- .calcAllosomeCopyNumber(seg.allosome$seg.mean, r$purity,
            r$ploidy, seg.allosome$N, seg.allosome$N.ref, offset)
        Ci <- .roundAllosomeCopyNumber(C.raw, test.num.copy)
        C <- Ci$C
        n.diploid <- nrow(r$seg)

        sa <- seg.allosome[, setdiff(colnames(seg.allosome), "N.ref")]
        sa$C <- C
        sa$size <- .getSegSizes(sa)
        r$seg$N <- 2
        for (col in setdiff(colnames(r$seg), colnames(sa))) sa[[col]] <- NA
        for (col in setdiff(colnames(sa), colnames(r$seg))) r$seg[[col]] <- NA
        r$seg <- rbind(r$seg, sa[, colnames(r$seg)])

        r$ML.C <- c(r$ML.C, C)
        r$opt.C <- c(r$opt.C, C.raw)
        r$ML.Subclonal <- c(r$ML.Subclonal, Ci$subclonal)
        r$log.ratio.offset <- c(r$log.ratio.offset, rep(offset, n))
        if (!is.null(r$C.likelihood)) {
            r$C.likelihood <- rbind(r$C.likelihood,
                matrix(NA, nrow = n, ncol = ncol(r$C.likelihood)))
        }
        if (is(r$C.posterior, "data.frame")) {
            cp <- r$C.posterior[rep(NA_integer_, n), , drop = FALSE]
            cp$ML.C <- C
            cp$Opt.C <- C.raw
            cp$ML.Subclonal <- Ci$subclonal
            r$C.posterior <- rbind(r$C.posterior, cp)
            rownames(r$C.posterior) <- NULL
        }
        r$gene.calls <- .addAllosomeGeneCalls(r$gene.calls,
            r$seg[n.diploid + seq_len(n), ], tumor, log.ratio, n.diploid,
            chr.hash)
        r
    })
}

# Gene-level calls for allosome segments, appended to the diploid calls.
.addAllosomeGeneCalls <- function(gene.calls, seg.allosome, tumor, log.ratio,
    seg.id.offset, chr.hash) {
    if (!is(gene.calls, "data.frame")) return(gene.calls)
    seg <- seg.allosome
    seg$weight.flagged <- FALSE
    allo.calls <- .getGeneCalls(seg, tumor, log.ratio,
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

# Segments with diploid normal copy number, e.g. for log-ratio histograms
.getDiploidSegments <- function(seg) {
    if (is.null(seg$N)) return(seg)
    seg[is.na(seg$N) | seg$N == 2, ]
}
