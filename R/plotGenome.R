# Genome-wide diagnostic plots of the segmentation step (plot.cnv = TRUE).

# Fraction of genome by segment log2 ratio; with provided segmentation, the
# original and the PureCN segmentation are shown in two panels.
#' @importFrom ggplot2 ggplot aes geom_col facet_wrap labs scale_y_continuous
#'             expansion
.plotSegmentationHist <- function(seg, segProvided = NULL, sampleid = NULL) {
    h <- function(s, what) {
        x <- rep(s$seg.mean, s$num.mark)
        x <- x[is.finite(x)]
        hh <- hist(x, breaks = 100, plot = FALSE)
        data.frame(x = hh$mids, y = hh$counts / sum(hh$counts),
            w = min(diff(hh$breaks)), what = what)
    }
    d <- h(seg, "PureCN segmentation")
    if (!is.null(segProvided)) d <- rbind(h(segProvided, "original segmentation"), d)
    d$what <- factor(d$what, levels = unique(d$what))
    ggplot(d, aes(x = .data$x, y = .data$y)) +
        geom_col(width = d$w * 0.9, fill = .purecn.colors[["germline"]]) +
        (if (nlevels(d$what) > 1) facet_wrap(~what, ncol = 1, scales = "free_y")) +
        scale_y_continuous(name = "Fraction of genome",
            expand = expansion(mult = c(0, 0.05))) +
        labs(x = "Segment log2 ratio",
             title = paste(c(if (length(sampleid) && !is.na(sampleid)) sampleid,
                 "segment log2 ratios"), collapse = "  \u00b7  ")) +
        .theme_purecn(grid = "y")
}

# Interval log2 ratios along the genome; colored by on/off-target and with
# segments (orange) if provided. x: GRanges of the intervals.
#' @importFrom ggplot2 geom_point geom_segment scale_colour_manual guide_legend
#'             coord_cartesian
.plotGenomeLogRatios <- function(x, log.ratio, on.target = NULL, seg = NULL,
                                 title = NULL, chr.hash = NULL) {
    d <- data.frame(chr = as.character(seqnames(x)), pos = (start(x) + end(x)) / 2,
        log.ratio = log.ratio,
        kind = if (is.null(on.target)) "interval" else
            ifelse(on.target, "on-target", "off-target"))
    d <- d[is.finite(d$log.ratio), ]
    if (!nrow(d)) return(NULL)
    chrs <- .orderChromosomes(c(d$chr, seg$chr), chr.hash)
    len <- tapply(c(d$pos, seg$end), factor(c(d$chr, seg$chr), chrs), max, default = 0)
    L <- .genomeLayout(chrs, len)
    d$x <- L$x(d$chr, d$pos)
    lim <- quantile(d$log.ratio, c(0.0005, 0.9995))
    lim <- c(floor(lim[1] * 2) / 2, ceiling(lim[2] * 2) / 2)
    d$y <- pmin(pmax(d$log.ratio, lim[1]), lim[2])

    kinds <- intersect(c("on-target", "off-target", "interval"), unique(d$kind))
    cols <- c(`on-target` = .purecn.colors[["germline"]],
        `off-target` = .purecn.colors[["somatic"]],
        interval = .purecn.colors[["germline"]], segment = .purecn.colors[["fit"]])
    keys <- c(if (length(kinds) > 1 || kinds != "interval") kinds,
        if (!is.null(seg)) "segment")
    alpha <- min(0.5, max(0.05, 5000 / nrow(d)))
    d <- d[order(d$kind == "off-target"), ]

    p <- ggplot() + .genomeBands(L) +
        geom_hline(yintercept = 0, colour = .purecn.colors[["ref"]], linewidth = 0.3) +
        geom_point(data = d, aes(x = .data$x, y = .data$y, colour = .data$kind),
            size = 0.5, stroke = 0, alpha = alpha)
    if (!is.null(seg) && nrow(seg)) {
        seg <- seg[seg$chr %in% chrs, ]
        seg$x0 <- L$x(seg$chr, seg$start)
        seg$x1 <- L$x(seg$chr, seg$end)
        seg$y <- pmin(pmax(seg$seg.mean, lim[1]), lim[2])
        p <- p + geom_segment(data = seg, aes(x = .data$x0, xend = .data$x1,
            y = .data$y, yend = .data$y, colour = "segment"), linewidth = 0.9)
    }
    lty <- c(`on-target` = 0, `off-target` = 0, interval = 0, segment = 1)
    shp <- c(`on-target` = 16, `off-target` = 16, interval = 16, segment = NA)
    labs.k <- c(`on-target` = "on-target interval", `off-target` = "off-target interval",
        interval = "interval", segment = "segment mean")
    p + .genomeScale(L) +
        scale_colour_manual(name = NULL, values = cols, limits = names(cols),
            breaks = keys, labels = labs.k[keys],
            guide = if (length(keys)) guide_legend(override.aes = list(alpha = 1,
                size = 2.2, linetype = unname(lty[keys]), shape = unname(shp[keys]),
                linewidth = 0.9)) else "none") +
        scale_y_continuous(name = "Copy number log2 ratio") +
        coord_cartesian(ylim = lim) +
        labs(title = title) +
        .theme_purecn()
}

# Replaces the DNAcopy plots of the CBS segmentation
.plotSegmentationCBS <- function(segment.CNA.obj, normal, chr.hash, sampleid = NULL) {
    out <- segment.CNA.obj$output
    num2chr <- setNames(as.character(chr.hash$chr), chr.hash$number)
    seg <- data.frame(chr = num2chr[as.character(out$chrom)], start = out$loc.start,
        end = out$loc.end, seg.mean = out$seg.mean)
    dat <- segment.CNA.obj$data
    chr <- num2chr[as.character(as.vector(dat$chrom))]
    x <- GRanges(chr, IRanges(start = dat$maploc, width = 1))
    .plotGenomeLogRatios(x, dat[[3]], seg = seg, chr.hash = chr.hash,
        title = paste(c(if (length(sampleid) && !is.na(sampleid)) sampleid,
            "CBS segmentation"), collapse = "  \u00b7  "))
}
