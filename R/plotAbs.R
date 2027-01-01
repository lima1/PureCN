#' Plots for analyzing PureCN solutions
#'
#' This function provides various plots for finding correct purity and ploidy
#' combinations in the results of a \code{\link{runAbsoluteCN}} call.
#'
#' All plots are drawn with \pkg{ggplot2} and printed to the active graphics
#' device. The plot objects are also returned invisibly, so they can be
#' modified or saved, for example with \code{ggplot2::ggsave}.
#'
#' @param res Return object of the \code{\link{runAbsoluteCN}} function.
#' @param id Candidate solutions to be plotted. \code{id=1} will draw the
#' plot for the maximum likelihood solution.
#' @param type Different types of plots. \code{hist} will plot a histogram,
#' assigning log-ratio peaks to integer values. \code{overview} will plot all
#' local optima, sorted by likelihood. \code{BAF} plots
#' something like a B-allele frequency plot known from SNP arrays: it plots
#' allele frequencies of germline variants (or most likely germline when status
#' is not available) against copy number. \code{AF} plots observed allelic
#' fractions against expected (purity), maximum likelihood (optimal
#' multiplicity) allelic fractions. \code{all} plots types \code{BAF} and
#' \code{AF} for all local optima, and is useful for generating a PDF for
#' manual inspection.
#' @param chr If \code{NULL}, show all chromosomes, otherwise only the ones
#' specified (\code{type="BAF"} only).
#' @param germline.only If \code{TRUE}, show only variants most likely being
#' germline in BAF plot. Useful to set to \code{FALSE} (in combination with
#' \code{chr}) to study potential artifacts.
#' @param show.contour For \code{type="overview"}, display contour plot.
#' @param purity Display expected integer copy numbers for purity, defaults to
#' purity of the solution (\code{type="hist"} and \code{"AF"} only).
#' @param ploidy Display expected integer copy numbers for ploidy, defaults to
#' ploidy of the solution (\code{type="hist"} and \code{"AF"} only).
#' @param alpha Add transparency to the plot if VCF contains many variants
#' (>2000, \code{type="AF"} and \code{type="BAF"} only).
#' @param show.segment.means Show segment means in germline allele frequency
#' plot?  If \code{both}, show SNVs and segment means. If \code{SNV} show all
#' SNVs. Only for \code{type="AF"}.
#' @param max.mapping.bias Exclude variants with high mapping bias from
#' plotting. Note that bias is reported on an inverse scale; a variant with
#' mapping bias of 1 has no bias. (\code{type="AF"} and \code{type="BAF"}
#' only).
#' @param palette.name Deprecated and ignored. Variant groups are now shown
#' with a fixed, colorblind-safe palette (color: called status, shape: prior).
#' @param col.snps The color used for germline SNPs.
#' @param col.chr.shading The color used for shading alternate chromosomes.
#' @param \dots Ignored; kept for backwards compatibility (arguments were
#' passed to the base graphics \code{plot} function in earlier versions).
#' @return Invisibly, the \code{ggplot} object (\code{type="hist"},
#' \code{"overview"} and \code{"BAF"}), a \code{gtable} (\code{type="AF"}),
#' or a list of these (\code{type="all"}).
#' @author Markus Riester
#' @seealso \code{\link{runAbsoluteCN}}
#' @examples
#'
#' data(purecn.example.output)
#' plotAbs(purecn.example.output, type="overview")
#' # plot details for the maximum likelihood solution (rank 1)
#' plotAbs(purecn.example.output, 1, type="hist")
#' plotAbs(purecn.example.output, 1, type="BAF")
#' plotAbs(purecn.example.output, 1, type = "BAF", chr="chr2")
#'
#' @export plotAbs
#' @importFrom ggplot2 ggplot aes geom_point geom_segment geom_hline geom_vline
#'             geom_col geom_text geom_label geom_rect geom_contour geom_blank
#'             geom_histogram facet_grid facet_wrap scale_colour_manual
#'             scale_shape_manual scale_linetype_manual scale_alpha_manual
#'             scale_fill_gradientn scale_y_continuous scale_x_log10
#'             sec_axis guide_legend guide_colourbar labs coord_cartesian
#'             expansion ggplotGrob .data after_stat
#' @importFrom gridExtra arrangeGrob
#' @importFrom graphics hist
#' @importFrom grDevices adjustcolor grey
#' @importFrom stats setNames
plotAbs <- function(res, id = 1,
type = c("hist", "overview", "BAF", "AF", "all"),
chr = NULL, germline.only = TRUE, show.contour = FALSE, purity = NULL,
ploidy = NULL, alpha = TRUE, show.segment.means = c("SNV", "segments", "both"),
max.mapping.bias = 0.8, palette.name = NULL,
col.snps = "#257de0", col.chr.shading = "#f3f3f3", ...) {
    type <- match.arg(type)

    if (!is.numeric(id) || id < 1 || id > length(res$results)) {
        .stopUserError("No solution with id ", id)
    }
    if (is.null(purity)) purity <- res$results[[id]]$purity
    if (is.null(ploidy)) ploidy <- res$results[[id]]$ploidy

    if (type == "hist") {
        p <- .plotTypeHist(res, id, purity, ploidy, col.snps)
    } else if (type == "BAF") {
        p <- .plotTypeBAF(res, id, chr, alpha, max.mapping.bias,
                     germline.only, col.snps, col.chr.shading)
    } else if (type == "AF") {
        p <- .plotTypeAF(res, id, purity, ploidy, alpha, max.mapping.bias,
                    match.arg(show.segment.means), col.snps)
    } else if (type == "all") {
        p <- list()
        for (i in seq_along(res$results)) {
            p <- c(p, list(plotAbs(res, i, type = "hist", col.snps = col.snps)))
            if (!is.null(res$input$vcf) &&
                !is.null(res$results[[i]]$SNV.posterior)) {
                p <- c(p, list(
                    plotAbs(res, i, type = "BAF", alpha = alpha,
                        max.mapping.bias = max.mapping.bias, col.snps = col.snps,
                        col.chr.shading = col.chr.shading),
                    plotAbs(res, i, type = "AF", alpha = alpha,
                        max.mapping.bias = max.mapping.bias,
                        show.segment.means = show.segment.means, col.snps = col.snps)))
            }
        }
        return(invisible(p))
    } else {
        p <- .plotTypeOverview(res, show.contour)
    }
    if (is.null(p)) return(invisible(NULL))
    .printPlot(p)
}

.matrixTotalPloidyToTumorPloidy <- function(ca) {
    ploidy <- as.numeric(rownames(ca))

    tumor.ploidy <- lapply(as.numeric(colnames(ca)), function(purity)
        (ploidy - 2 * (1 - purity)) / purity)

    tumor.ploidy.i <- lapply(tumor.ploidy, function(x)
        sapply(ploidy, function(i) ifelse(min(abs(x-i)) < 1,
             which.min(abs(x-i)), NA)))

    cc <- do.call(cbind, lapply(seq_along(tumor.ploidy.i), function(i)
        ca[tumor.ploidy.i[[i]],i]))

    colnames(cc) <- colnames(ca)
    rownames(cc) <- rownames(ca)
    cc
}

.getVariantPosteriors <- function(res, id, max.mapping.bias = NULL) {
    r <- res$results[[id]]$SNV.posterior$posteriors
    if (!is.null(r) && !is.null(max.mapping.bias)) {
        r <- r[r$MAPPING.BIAS >= max.mapping.bias &
               r$MAPPING.BIAS <= (2 - max.mapping.bias), ]
    }
    r
}

.calcExpectedRatio <- function(C, purity, ploidy) {
    (purity * C + 2*(1-purity))/( purity*ploidy + 2*(1-purity))
}

.calcIdealPeaks <- function(seg, purity, ploidy) {
    seg.split <- split(seg, round(seg$C,digits = 1))
    idx <- sapply(seg.split, nrow) > 2 |
        ( sapply(seg.split, function(x) x$C[1]) <= 7 &
          sapply(seg.split, function(x) x$C[1]) %in% 0:7 )
    peak.ideal.means <- log2(sapply(sapply(seg.split[idx],
        function(x) x$C[1]), function(j) .calcExpectedRatio(j, purity, ploidy)))
}


.plotTypeHist <- function(res, id, purity, ploidy, col.snps) {
    seg <- .getDiploidSegments(res$results[[id]]$seg)

    custom.solution <- purity != res$results[[id]]$purity &&
                       ploidy != res$results[[id]]$ploidy

    peak.ideal.means <- .calcIdealPeaks(seg, purity, ploidy)
    if (custom.solution) {
        peak.ideal.means <- log2(sapply(0:7, function(j)
                                        .calcExpectedRatio(j, purity, ploidy)))
        names(peak.ideal.means) <- 0:7
    }
    peak.ideal.means <- peak.ideal.means[is.finite(peak.ideal.means)]

    # try to avoid plotting log-ratio outliers from artifacts
    minLogRatio <- max(min(seg$seg.mean), peak.ideal.means[1] * 2)
    logRatio <- rep(seg$seg.mean, seg$num.mark)
    minLogRatio <- min(minLogRatio, quantile(logRatio, probs = 0.01))
    logRatio <- logRatio[logRatio >= minLogRatio]

    # estimate genome fractions
    h <- hist(logRatio, breaks = 75, plot = FALSE)
    d <- data.frame(x = h$mids, y = h$counts / sum(h$counts))
    w <- min(diff(h$breaks))

    ggplot(d) +
        geom_vline(xintercept = peak.ideal.means, colour = .purecn.colors[["fit"]],
            linetype = "22", linewidth = 0.5) +
        geom_col(aes(x = .data$x, y = .data$y), width = w * 0.9, fill = col.snps) +
        scale_x_continuous(name = "Copy number log2 ratio",
            sec.axis = sec_axis(~ ., breaks = unname(peak.ideal.means),
                labels = names(peak.ideal.means), name = "Copy number")) +
        scale_y_continuous(name = "Fraction of genome",
            expand = expansion(mult = c(0, 0.05))) +
        labs(title = .plotTitle(res, id, purity, ploidy),
             subtitle = "Segment log2 ratios weighted by number of intervals; dashed lines: expected log2 ratios of integer copy numbers") +
        .theme_purecn(grid = "y")
}

.plotTypeOverview <- function(res, show.contour) {
    xc <- .matrixTotalPloidyToTumorPloidy(res$candidates$all)
    xc[is.infinite(xc)] <- min(xc[!is.infinite(xc)], na.rm = TRUE)
    xc[is.na(xc)] <- min(xc[!is.infinite(xc)], na.rm = TRUE)
    xc[xc < quantile(xc, p = 0.2)] <- quantile(xc, probs = 0.2)

    # cell boundaries halfway between grid points (grid is not uniform)
    edges <- function(v) {
        m <- (v[-1] + v[-length(v)]) / 2
        w <- if (length(v) > 1) diff(v) else 0.05
        list(lo = c(v[1] - w[1] / 2, m), hi = c(m, v[length(v)] + w[length(w)] / 2))
    }
    yv <- as.numeric(rownames(xc))
    xv <- as.numeric(colnames(xc))
    ey <- edges(yv)
    ex <- edges(xv)
    d <- expand.grid(i = seq_along(yv), j = seq_along(xv))
    d$ploidy <- yv[d$i]
    d$purity <- xv[d$j]
    d$y0 <- ey$lo[d$i]
    d$y1 <- ey$hi[d$i]
    d$x0 <- ex$lo[d$j]
    d$x1 <- ex$hi[d$j]
    d$z <- as.vector(xc) - max(xc)
    opt <- data.frame(rank = seq_along(res$results),
        purity = sapply(res$results, function(x) x$purity),
        ploidy = sapply(res$results, function(x) x$ploidy),
        flagged = sapply(res$results, function(x) isTRUE(x$flag)),
        comment = sapply(res$results, function(x)
            if (length(x$flag_comment) && !is.na(x$flag_comment[1]))
                tolower(x$flag_comment[1]) else ""))
    # other optima fade with rank; rank 1 is drawn last, on top
    opt$alpha <- pmax(0.45, 1 - 0.08 * (opt$rank - 1))
    best <- opt[1, ]
    others <- opt[-1, , drop = FALSE]
    others <- others[order(-others$rank), , drop = FALSE]

    # callout of the best solution: above the point, or below near the top edge;
    # left/right aligned near the side edges
    xr <- range(c(d$x0, d$x1))
    yr <- range(c(d$y0, d$y1))
    above <- best$ploidy < yr[1] + 0.8 * diff(yr)
    hj <- if (best$purity < xr[1] + 0.25 * diff(xr)) 0 else
        if (best$purity > xr[1] + 0.75 * diff(xr)) 1 else 0.5
    best$label <- sprintf("best: purity %.2f, ploidy %.2f%s", best$purity,
        best$ploidy, if (best$flagged) paste0("\nflagged: ", best$comment) else "")
    halo <- grDevices::adjustcolor("white", 0.8)
    rankLabel <- function(d) geom_label(data = d, aes(label = .data$rank,
        alpha = .data$alpha), nudge_x = 0.012 * diff(xr), nudge_y = 0.025 * diff(yr),
        hjust = 0, vjust = 0, size = 2.7, fontface = "bold", colour = "#191919",
        fill = halo, linewidth = 0, label.padding = unit(0.08, "lines"))

    p <- ggplot(d, aes(x = .data$purity, y = .data$ploidy)) +
        geom_rect(aes(xmin = .data$x0, xmax = .data$x1, ymin = .data$y0,
            ymax = .data$y1, fill = .data$z))
    if (show.contour) {
        p <- p + geom_contour(aes(z = .data$z), colour = "white", linewidth = 0.3,
            alpha = 0.7, bins = 8)
    }
    # crosshair of the best solution, with a halo so it shows on light and dark cells
    for (lw in list(c(1.1, "white"), c(0.4, "#191919"))) {
        p <- p + geom_vline(xintercept = best$purity, linewidth = as.numeric(lw[1]),
                colour = lw[2], linetype = if (lw[2] == "white") "solid" else "22",
                alpha = if (lw[2] == "white") 0.7 else 0.8) +
            geom_hline(yintercept = best$ploidy, linewidth = as.numeric(lw[1]),
                colour = lw[2], linetype = if (lw[2] == "white") "solid" else "22",
                alpha = if (lw[2] == "white") 0.7 else 0.8)
    }
    if (nrow(others)) {
        # white halo under the outline, so rings show on light and dark cells
        p <- p + geom_point(data = others, aes(alpha = .data$alpha), shape = 21,
                size = 2.6, stroke = 2, colour = "white", fill = NA) +
            geom_point(data = others, aes(alpha = .data$alpha), shape = 21,
                size = 2.6, stroke = 0.7, colour = "#191919",
                fill = ifelse(others$flagged, NA, "white")) +
            rankLabel(others)
    }
    sampleid <- res$input$sampleid
    p + geom_point(data = best, shape = 21, size = 4.4, stroke = 1.2,
            colour = "white", fill = .purecn.colors[["fit"]]) +
        geom_label(data = best, aes(label = .data$label),
            nudge_y = (if (above) 1 else -1) * 0.07 * diff(yr),
            vjust = if (above) 0 else 1, hjust = hj, size = 2.9, lineheight = 0.95,
            colour = "#191919", fill = halo, linewidth = 0,
            label.padding = unit(0.15, "lines")) +
        ggplot2::scale_alpha_identity() +
        scale_fill_gradientn(colours = .purecn.sequential,
            name = "Copy-number log-likelihood of the coverage grid search (relative to maximum)",
            guide = guide_colourbar(title.position = "top",
                theme = theme(legend.key.width = unit(14, "lines"),
                              legend.key.height = unit(0.5, "lines")))) +
        scale_x_continuous(name = "Purity", expand = expansion(0)) +
        scale_y_continuous(name = "Tumor ploidy", expand = expansion(0)) +
        coord_cartesian(clip = "off") +
        labs(title = paste(c(if (!is.null(sampleid) && length(sampleid)) sampleid,
                "local optima"), collapse = "  \u00b7  "),
             subtitle = "Orange: best solution \u00b7 numbers: final rank \u00b7 ring: flagged") +
        .theme_purecn()
}

# ------------------------------------------------------------------ BAF plot

# Allelic imbalance of segments, from 0 (none) to 1 (strong), for variants
# with position-specific mapping bias information.
.allelicImbalanceScore <- function(r, idx, rho) {
    rr <- r[idx & !r$FLAGGED & r$pon.count > 0 & !is.na(r$ML.M), ]
    if (!nrow(rr)) return(NULL)
    size <- round(mean(rr$depth))
    if (is.null(rho)) rho <- 1 / (1 + size)
    max_value <- dbetabinom(round(size * 0.5), size = size, prob = 0.5,
        rho = rho, log = TRUE)
    min_value <- (dbetabinom(round(size * 0.8), size = size, prob = 0.5,
        rho = rho, log = TRUE) - min(max_value, 0)) * 20
    zz <- sapply(split(rr$ALLELIC.IMBALANCE, rr$seg.id),
        function(x) sum(x - min(max_value, 0)))
    zz[zz > 0] <- 0
    zz[zz < min_value] <- min_value
    zz / min_value
}

.plotTypeBAF <- function(res, id, chr, alpha, max.mapping.bias,
                         germline.only, col.snps, col.chr.shading,
                         max.C = 8) {
    if (is.null(res$input$vcf)) {
        .stopUserError("runAbsoluteCN was run without a VCF file.")
    }
    sol <- res$results[[id]]
    p <- sol$purity
    tau <- sol$ploidy
    cols <- .purecn.colors
    cols[["germline"]] <- col.snps
    cols[["band"]] <- col.chr.shading

    r <- .getVariantPosteriors(res, id, NULL)
    if (!is.null(chr)) {
        if (!any(r$chr %in% chr) && !any(as.character(seqnames(res$input$log.ratio)) %in% chr)) {
            .stopUserError(paste(chr, collapse = ","),
                " not valid chromosome name(s). ",
                "Valid names are: ",
                paste(unique(r$chr), collapse = ","))
        }
    }
    idx <- if (germline.only) !r$ML.SOMATIC else rep(TRUE, nrow(r))
    if (!is.null(max.mapping.bias)) {
        idx <- idx & r$MAPPING.BIAS >= max.mapping.bias &
            r$MAPPING.BIAS <= (2 - max.mapping.bias)
    }
    imbalance <- .allelicImbalanceScore(r, idx, rho = res$input$mapping.bias.rho)

    chr.hash <- res$input$chr.hash
    if (is.null(chr.hash)) {
        chr.hash <- .getChrHash(seqlevels(res$input$log.ratio))
    }
    num2chr <- setNames(as.character(chr.hash$chr), chr.hash$number)

    # --- data
    snv <- data.frame(chr = as.character(r$chr), pos = r$start, baf = r$AR,
        log.ratio = r$log.ratio, somatic = r$ML.SOMATIC, seg.id = r$seg.id,
        M = r$ML.M.SEGMENT,
        contamination = r$GERMLINE.CONTHIGH > 0.5 | r$GERMLINE.CONTLOW > 0.5)
    snv$imbalance <- if (is.null(imbalance)) 0 else {
        x <- imbalance[as.character(snv$seg.id)]
        x[is.na(x)] <- 0
        x
    }
    M.seg <- tapply(snv$M, snv$seg.id, function(x) x[1])
    snv <- snv[idx, ]
    lr <- res$input$log.ratio
    iv <- data.frame(chr = as.character(seqnames(lr)),
        pos = (start(lr) + end(lr)) / 2, log.ratio = lr$log.ratio)
    iv <- iv[is.finite(iv$log.ratio), ]
    seg <- sol$seg
    seg <- data.frame(id = seq_len(nrow(seg)),
        chr = num2chr[as.character(seg$chrom)],
        start = seg$loc.start, end = seg$loc.end, seg.mean = seg$seg.mean,
        C = sol$ML.C, N = if (is.null(seg$N)) 2 else seg$N,
        subclonal = if (is.null(sol$ML.Subclonal)) FALSE else sol$ML.Subclonal)
    seg$M <- as.numeric(M.seg[as.character(seg$id)])
    seg$M[seg$N < 2] <- NA                 # haploid chrX/Y of males
    seg$b1 <- with(seg, (p * M + (1 - p)) / (p * C + 2 * (1 - p)))
    seg$b2 <- 1 - seg$b1

    chrs <- .orderChromosomes(c(iv$chr, seg$chr), chr.hash)
    if (!is.null(chr)) chrs <- intersect(chrs, chr)
    iv <- iv[iv$chr %in% chrs, ]
    snv <- snv[snv$chr %in% chrs, ]
    seg <- seg[seg$chr %in% chrs, ]
    single <- length(chrs) == 1

    len <- pmax(tapply(iv$pos, factor(iv$chr, chrs), max, default = 0),
        tapply(seg$end, factor(seg$chr, chrs), max, default = 0), na.rm = TRUE)
    L <- .genomeLayout(chrs, len)
    iv$x <- L$x(iv$chr, iv$pos)
    snv$x <- L$x(snv$chr, snv$pos)
    seg$x0 <- L$x(seg$chr, seg$start)
    seg$x1 <- L$x(seg$chr, seg$end)

    panels <- c("B-allele frequency", "Copy number log2 ratio", "Copy number")
    P <- function(i) factor(panels[i], levels = panels)

    snv$kind <- ifelse(snv$contamination, "contamination",
        ifelse(snv$somatic, "somatic", "germline"))
    pts.baf <- data.frame(x = snv$x, y = snv$baf, panel = P(rep(1, nrow(snv))),
        kind = snv$kind)
    fit.baf <- rbind(
        data.frame(x0 = seg$x0, x1 = seg$x1, y = seg$b1, panel = P(rep(1, nrow(seg)))),
        data.frame(x0 = seg$x0, x1 = seg$x1, y = seg$b2, panel = P(rep(1, nrow(seg)))))
    fit.baf <- fit.baf[is.finite(fit.baf$y), ]

    lr.lim <- quantile(iv$log.ratio, c(0.001, 0.999))
    lr.lim <- c(floor(lr.lim[1] * 2) / 2, ceiling(lr.lim[2] * 2) / 2)
    squish <- function(y, lim) pmin(pmax(y, lim[1]), lim[2])
    pts.lr <- data.frame(x = iv$x, y = squish(iv$log.ratio, lr.lim),
        panel = P(rep(2, nrow(iv))))
    pts.snv.lr <- if (single) data.frame(x = snv$x, y = squish(snv$log.ratio, lr.lim),
        panel = P(rep(2, nrow(snv))), kind = snv$kind) else NULL
    fit.lr <- data.frame(x0 = seg$x0, x1 = seg$x1,
        y = squish(seg$seg.mean, lr.lim), panel = P(rep(2, nrow(seg))))

    peaks <- .calcIdealPeaks(.getDiploidSegments(sol$seg), p, tau)
    # haploid chrX/Y of males: R = 2/Nref * (p C + (1 - p)) / (p tau + 2 (1 - p)),
    # with the same log-ratio offset as the diploid peaks
    haploid <- single && nrow(seg) &&
        sum((seg$end - seg$start)[seg$N < 2]) > 0.5 * sum(seg$end - seg$start)
    if (haploid && "2" %in% names(peaks)) {
        D <- p * tau + 2 * (1 - p)
        d <- peaks[["2"]] - log2((2 * p + 2 * (1 - p)) / D)
        n.ref <- if (identical(res$input$sex.reference, "M")) 1 else 2
        C <- as.numeric(names(peaks))
        peaks <- setNames(log2(2 / n.ref * (p * C + (1 - p)) / D) + d, names(peaks))
    }
    peaks <- peaks[is.finite(peaks) & peaks >= lr.lim[1] & peaks <= lr.lim[2]]
    ref.lr <- data.frame(y = unname(peaks), label = paste0("C=", names(peaks)),
        panel = P(rep(2, length(peaks))))

    ymax <- min(max(c(4, seg$C), na.rm = TRUE), max.C)
    cn <- rbind(
        data.frame(x0 = seg$x0, x1 = seg$x1, y = pmin(seg$C, ymax), what = "total",
            subclonal = seg$subclonal),
        data.frame(x0 = seg$x0, x1 = seg$x1, y = seg$M, what = "minor",
            subclonal = seg$subclonal))
    cn <- cn[is.finite(cn$y), ]
    cn$panel <- P(rep(3, nrow(cn)))
    high <- seg[seg$C > ymax, ]
    ref.cn <- data.frame(y = 0:floor(ymax), panel = P(rep(3, floor(ymax) + 1)))
    blank <- data.frame(x = NA_real_, y = c(if (is.null(imbalance)) 0 else -0.07, if (single) 1.1 else 1,
        lr.lim, -0.15, ymax + 0.6), panel = P(c(1, 1, 2, 2, 3, 3)))
    xr <- range(c(L$bands$x0, L$bands$x1))
    lab.x <- xr[2] + diff(xr) * 0.006

    kinds <- intersect(c("germline", "somatic", "contamination"), unique(snv$kind))
    keys <- c(kinds, "fit", "total", if (any(cn$what == "minor")) "minor")
    key.labels <- c(germline = "germline SNP", somatic = "somatic variant",
        contamination = "possible contamination", fit = "PureCN fit",
        total = "total copy number", minor = "minor copy number")
    key.shape <- c(germline = 16, somatic = 16, contamination = 2, fit = NA,
        total = NA, minor = NA)
    key.lty <- c(germline = 0, somatic = 0, contamination = 0, fit = 1,
        total = 1, minor = 2)
    alpha.pts <- if (!alpha) 1 else if (single) 0.6 else
        min(0.6, max(0.12, 2000 / max(1, nrow(snv)) * 0.3))

    g <- ggplot() + .genomeBands(L, fill = cols[["band"]]) +
        geom_blank(data = blank, aes(x = .data$x, y = .data$y)) +
        geom_blank(data = data.frame(x = xr), aes(x = .data$x), inherit.aes = FALSE) +
        geom_hline(data = data.frame(y = 0.5, panel = P(1)),
            aes(yintercept = .data$y), colour = cols[["ref"]], linewidth = 0.3) +
        geom_hline(data = ref.lr, aes(yintercept = .data$y), colour = cols[["ref"]],
            linewidth = 0.3) +
        geom_hline(data = ref.cn, aes(yintercept = .data$y), colour = cols[["grid"]],
            linewidth = 0.3) +
        geom_text(data = ref.lr, aes(x = lab.x, y = .data$y, label = .data$label),
            hjust = 0, size = 2.6, colour = cols[["text2"]]) +
        geom_point(data = pts.lr, aes(x = .data$x, y = .data$y),
            colour = cols[["interval"]], size = 0.35, stroke = 0,
            alpha = if (single) 0.35 else 0.08)
    if (!is.null(imbalance) && any(snv$imbalance > 0.05)) {
        ai <- snv[snv$imbalance > 0.05, ]
        g <- g + geom_segment(data = data.frame(x = ai$x, panel = P(rep(1, nrow(ai)))),
            aes(x = .data$x, xend = .data$x), y = -0.065, yend = -0.02,
            colour = grDevices::grey(1 - 0.85 * ai$imbalance), linewidth = 0.3)
    }
    g <- g +
        geom_point(data = rbind(pts.baf, pts.snv.lr),
            aes(x = .data$x, y = .data$y, colour = .data$kind, shape = .data$kind),
            size = if (single) 1.1 else 0.55, stroke = if (single) 0.4 else 0.25,
            alpha = alpha.pts) +
        geom_segment(data = rbind(fit.baf, fit.lr), aes(x = .data$x0, xend = .data$x1,
            y = .data$y, yend = .data$y, colour = "fit"), linewidth = 0.9) +
        geom_segment(data = cn, aes(x = .data$x0, xend = .data$x1, y = .data$y,
            yend = .data$y, colour = .data$what, linetype = .data$what,
            alpha = .data$subclonal), linewidth = 0.8)
    if (!nrow(snv)) {
        g <- g + geom_text(data = data.frame(x = mean(xr), y = 0.5, panel = P(1),
            label = if (haploid) "no heterozygous SNPs: haploid in this sample"
                    else "no heterozygous SNPs"),
            aes(x = .data$x, y = .data$y, label = .data$label), vjust = -0.6,
            size = 3, colour = cols[["text2"]])
    }
    if (nrow(high)) {
        g <- g + geom_label(data = data.frame(x = (high$x0 + high$x1) / 2, y = ymax,
            label = format(round(high$C, 1), nsmall = 1), panel = P(rep(3, nrow(high)))),
            aes(x = .data$x, y = .data$y, label = .data$label), size = 2.5,
            linewidth = 0, label.padding = unit(0.1, "lines"), fill = "white",
            colour = cols[["total"]], vjust = 0)
    }
    # centromeres and arm labels in the chromosome view: arm-level events
    # are easy to spot. Omitted in the genome view to keep it clean.
    cen <- if (single) tryCatch(.getCentromeres(res), error = function(e) NULL)
    if (length(cen)) {
        cen <- data.frame(chr = as.character(seqnames(cen)),
            pos = (start(cen) + end(cen)) / 2)
        cen <- cen[cen$chr %in% chrs & !duplicated(cen$chr), ]
        cen <- cen[cen$pos < len[cen$chr], ]
    }
    if (length(cen) && nrow(cen)) {
        cen$x <- L$x(cen$chr, cen$pos)
        g <- g + geom_vline(xintercept = cen$x, colour = "#bdbdbd",
            linewidth = 0.35, linetype = "12")
        arms <- data.frame(x = c((xr[1] + cen$x) / 2, (cen$x + xr[2]) / 2),
            label = c("p arm", "q arm"), panel = P(c(1, 1)))
        # acrocentric chromosomes: no data on the p arm
        if (sub("^chr", "", chrs) %in% c("13", "14", "15", "21", "22")) {
            arms <- arms[2, ]
        }
        g <- g + geom_text(data = arms, aes(x = .data$x, label = .data$label),
            y = 1.06, size = 2.6, colour = cols[["text2"]], vjust = 0)
    }
    cov <- tryCatch(paste(round(apply(geno(res$input$vcf)$DP, 2, mean, na.rm = TRUE)),
        collapse = ";"), error = function(e) NULL)
    g + .genomeScale(L) +
        scale_colour_manual(name = NULL, values = cols[keys], limits = keys,
            labels = key.labels[keys],
            guide = guide_legend(nrow = 1, override.aes = list(size = 2.2, alpha = 1,
                colour = unname(cols[keys]), linewidth = 0.8,
                linetype = unname(key.lty[keys]), shape = unname(key.shape[keys])))) +
        scale_shape_manual(values = c(germline = 16, somatic = 16, contamination = 2),
            guide = "none") +
        scale_linetype_manual(values = c(total = "solid", minor = "22"),
            limits = c("total", "minor"), guide = "none") +
        scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.45), guide = "none") +
        facet_grid(panel ~ ., scales = "free_y", switch = "y") +
        scale_y_continuous(name = NULL, expand = expansion(mult = 0.02),
            breaks = .bafPanelBreaks) +
        labs(title = .plotTitle(res, id),
             subtitle = .plotSubtitle(sol, if (!is.null(cov)) paste("mean coverage", cov))) +
        coord_cartesian(clip = "off") +
        .theme_purecn() +
        theme(strip.placement = "outside",
              strip.text.y.left = element_text(angle = 90, hjust = 0.5),
              axis.text.x = element_text(size = if (single) 8 else 7),
              panel.spacing.y = unit(0.9, "lines"),
              plot.margin = margin(8, 28, 6, 6))
}

# The BAF panel (the only one with a lower limit near 0) gets fixed breaks
.bafPanelBreaks <- function(lim) {
    if (lim[1] > -0.2 && lim[2] < 1.3) return(c(0, 0.25, 0.5, 0.75, 1))
    pretty(lim)
}

# ------------------------------------------------------------------ AF plot

# Variant classes for the AF plot: color = PureCN call, shape = prior
.getAFPlotClasses <- function(r, single.mode) {
    r$call <- ifelse(r$GERMLINE.CONTLOW > 0.9 | r$GERMLINE.CONTHIGH > 0.9,
        "contamination", ifelse(r$ML.SOMATIC, "somatic", "germline"))
    r$call <- factor(r$call, levels = c("germline", "somatic", "contamination"))
    if (single.mode) {
        r$prior <- ifelse(r$prior.somatic >= 0.9, "COSMIC",
            ifelse(r$prior.somatic >= 0.1, "novel", "dbSNP or POPAF"))
        r$prior <- factor(r$prior, levels = c("dbSNP or POPAF", "novel", "COSMIC"))
    } else {
        r$prior <- factor(ifelse(r$prior.somatic >= 0.1, "somatic in VCF",
            "germline in VCF"), levels = c("germline in VCF", "somatic in VCF"))
    }
    r
}

.sharedLegend <- function(p) {
    g <- ggplotGrob(p)
    i <- which(grepl("guide-box", g$layout$name) &
        !vapply(g$grobs, inherits, logical(1), "zeroGrob"))
    if (!length(i)) return(NULL)
    g$grobs[[i[1]]]
}

.plotTypeAF <- function(res, id, purity, ploidy, alpha, max.mapping.bias,
                        show.segment.means, col.snps) {
    if (is.null(res$input$vcf)) {
        .stopUserError("runAbsoluteCN was run without a VCF file.")
    }
    cols <- .purecn.colors
    cols[["germline"]] <- col.snps
    r <- .getVariantPosteriors(res, id, max.mapping.bias)

    vcf <- res$input$vcf[res$results[[id]]$SNV.posterior$vcf.ids]
    mbqs <- median(.getBQFromVcf(vcf, res$input$args$filterVcf$tumor.id.in.vcf), na.rm = TRUE)
    # should not happen, but avoid crash if it does
    if (is.na(mbqs) || is.null(mbqs) || !length(mbqs)) mbqs <- 30

    r <- .getAFPlotClasses(r, is.null(info(vcf)$SOMATIC))
    shapes <- setNames(c(16, 17, 15)[seq_len(nlevels(r$prior))], levels(r$prior))
    call.cols <- cols[c("germline", "somatic", "contamination")]
    alpha.pts <- if (alpha && nrow(r) > 2000) max(0.15, 2000 / nrow(r)) else 0.7

    seg <- .getDiploidSegments(res$results[[id]]$seg)
    xlim <- quantile(r$log.ratio[is.finite(r$log.ratio)], probs = c(0.001, 1 - 0.001),
        na.rm = TRUE)
    peaks <- .calcIdealPeaks(seg, purity, ploidy)

    # C m M labels at the expected positions
    cnLabels <- function(rr) {
        lab <- paste0(rr$ML.C, "m", rr$ML.M)
        keep <- !duplicated(lab) & as.character(rr$ML.C) %in% names(peaks)
        if (!any(keep)) return(NULL)
        data.frame(x = peaks[as.character(rr$ML.C[keep])], y = rr$ML.AR[keep],
            label = lab[keep])
    }
    pointScales <- list(
        scale_colour_manual(name = "PureCN call", values = call.cols, drop = FALSE,
            limits = levels(r$call), guide = guide_legend(order = 1)),
        scale_shape_manual(name = "Prior", values = shapes, drop = FALSE,
            limits = levels(r$prior), guide = guide_legend(order = 2)))
    th <- .theme_purecn(grid = "xy") + theme(legend.position = "none")
    labelLayer <- function(lab) if (is.null(lab)) NULL else
        geom_label(data = lab, aes(x = .data$x, y = .data$y, label = .data$label),
            size = 2.6, linewidth = 0, label.padding = unit(0.12, "lines"),
            fill = grDevices::adjustcolor("white", 0.85), colour = cols[["text"]])

    # likely contamination: on top, opaque and larger, so that they are not hidden
    contLayer <- function(d) {
        d <- d[d$call == "contamination", ]
        if (!nrow(d)) return(NULL)
        geom_point(data = d, aes(colour = .data$call, shape = .data$prior),
            size = 1.8, stroke = 0)
    }
    germ <- r[r$call != "somatic", ]
    p1 <- ggplot(germ, aes(x = .data$log.ratio, y = .data$AR))
    if (show.segment.means %in% c("both", "SNV")) {
        p1 <- p1 + geom_point(data = germ[germ$call != "contamination", ],
            aes(colour = .data$call, shape = .data$prior),
            size = 1, stroke = 0, alpha = alpha.pts) + contLayer(germ)
    }
    if (show.segment.means %in% c("both", "segments")) {
        idx.nna <- !is.na(germ$ML.M)
        key <- paste(germ$ML.M, germ$seg.id)[idx.nna]
        sm <- data.frame(x = tapply(germ$log.ratio[idx.nna], key, mean),
            y = tapply(germ$AR[idx.nna], key, mean),
            n = as.vector(table(key)[unique(sort(key))]))
        p1 <- p1 + geom_point(data = sm, aes(x = .data$x, y = .data$y, size = .data$n),
            colour = cols[["fit"]], alpha = if (show.segment.means == "both") 0.35 else 0.7,
            inherit.aes = FALSE) +
            ggplot2::scale_size_area(max_size = 6, guide = "none")
    }
    p1 <- p1 + labelLayer(cnLabels(germ[!is.na(germ$ML.M), ])) + pointScales +
        coord_cartesian(xlim = xlim, ylim = c(0, 1)) +
        labs(x = "Copy number log2 ratio", y = "Allelic fraction",
             subtitle = "Germline variants; labels: copy number (C) and multiplicity (m)") + th

    p2 <- ggplot(r, aes(x = .data$AR, y = .data$depth)) +
        geom_point(data = r[r$call != "contamination", ],
            aes(colour = .data$call, shape = .data$prior), size = 1,
            stroke = 0, alpha = alpha.pts) + contLayer(r) +
        scale_y_continuous(trans = "log2") + pointScales +
        labs(x = "Allelic fraction", y = "Coverage (log2 scale)",
             subtitle = "All variants") + th

    plots <- list(p1, p2)
    som <- r[r$call == "somatic", ]
    if (nrow(som)) {
        cont <- res$results[[id]]$SNV.posterior$posterior.contamination
        p3 <- ggplot(som, aes(x = .data$log.ratio, y = .data$AR)) +
            geom_point(aes(colour = .data$call, shape = .data$prior), size = 1.4,
                stroke = 0, alpha = 0.8)
        if (!is.null(cont) && cont > min(som$AR)) {
            p3 <- p3 + geom_hline(yintercept = cont, colour = cols[["text2"]],
                linetype = "22", linewidth = 0.4) +
                ggplot2::annotate("text", x = xlim[1], y = cont, vjust = -0.5,
                    hjust = 0, label = "estimated contamination", size = 2.6,
                    colour = cols[["text2"]])
        }
        p3 <- p3 + labelLayer(cnLabels(som)) + pointScales +
            coord_cartesian(xlim = xlim, ylim = c(0, 1)) +
            labs(x = "Copy number log2 ratio", y = "Allelic fraction",
                 subtitle = "Somatic variants") + th
        plots <- c(plots, list(p3))

        som.prior <- r[r$prior %in% c("novel", "COSMIC", "somatic in VCF") &
            r$call != "contamination", ]
        if (nrow(som.prior)) {
            cellFractions <- seq(0.01, 1, 0.01)
            power <- sapply(cellFractions, function(pw)
                calculatePowerDetectSomatic(mean(r$depth, na.rm = TRUE),
                    purity = purity, ploidy = max(ploidy, 1), cell.fraction = pw,
                    error = 10^(-mbqs / 10), verbose = FALSE)$power)
            if (max(power) > 0.8) {
                minFraction <- cellFractions[which(power > 0.8)[1]]
                powerLabel <- paste("power 0.8 at BQ", mbqs)
            } else {
                minFraction <- 1
                powerLabel <- paste("power", round(max(power), digits = 2), "at BQ", mbqs)
            }
            p4 <- ggplot(som.prior, aes(x = .data$CELLFRACTION)) +
                geom_histogram(binwidth = 0.05, boundary = 0, fill = cols[["somatic"]],
                    colour = "white", linewidth = 0.3) +
                geom_vline(xintercept = minFraction, colour = cols[["text2"]],
                    linetype = "22", linewidth = 0.4) +
                ggplot2::annotate("text", x = minFraction, y = Inf, vjust = 1.5,
                    hjust = 1.05, label = powerLabel, size = 2.6, colour = cols[["text2"]]) +
                scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
                coord_cartesian(xlim = c(0, 1)) +
                labs(x = "Cellular fraction", y = "Somatic variants",
                     subtitle = "Cellular fraction of somatic variants") +
                .theme_purecn(grid = "y")
            plots <- c(plots, list(p4))
        }
    }
    legend <- .sharedLegend(ggplot(r, aes(x = .data$AR, y = .data$depth)) +
        geom_point(aes(colour = .data$call, shape = .data$prior), size = 2) +
        pointScales + .theme_purecn() +
        theme(legend.box = "horizontal"))
    title <- grid::textGrob(.plotTitle(res, id, purity, ploidy), x = 0.01, hjust = 0,
        gp = grid::gpar(fontface = "bold", fontsize = 11))
    body <- arrangeGrob(grobs = lapply(plots, ggplotGrob),
        ncol = 2)
    arrangeGrob(title, legend, body, ncol = 1,
        heights = grid::unit.c(grid::unit(1.6, "lines"), grid::unit(2.4, "lines"),
            grid::unit(1, "null")))
}
