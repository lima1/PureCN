# Shared look of all PureCN plots (ggplot2).
#
# Colors: the first three slots of a categorical palette that stays distinguishable
# in all pairs, also for color vision deficiencies (blue, orange, aqua). Data are
# blue (or neutral grey), the PureCN model fit is always orange, somatic variants
# are aqua. Further categories use shapes or neutral greys, never more hues.

.purecn.colors <- c(
    germline = "#257de0", fit = "#f47230", somatic = "#00b894",
    total = "#191919", minor = "#8c8c8c", contamination = "#4d4d4d",
    interval = "#b9b9b9", band = "#f3f3f3", grid = "#e6e6e6", ref = "#d0d0d0",
    text = "#333333", text2 = "#666666", flagged = "#c98500")

# sequential scale (light to dark blue) for magnitudes such as likelihoods
.purecn.sequential <- c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b")

#' @importFrom ggplot2 theme_minimal theme element_blank element_text element_line
#'             margin unit
.theme_purecn <- function(base_size = 10, grid = c("none", "y", "xy")) {
    grid <- match.arg(grid)
    th <- theme_minimal(base_size = base_size) +
        theme(panel.grid = element_blank(),
              axis.text = element_text(colour = .purecn.colors[["text2"]],
                  size = base_size * 0.8),
              axis.title = element_text(colour = .purecn.colors[["text"]],
                  size = base_size * 0.9),
              strip.text = element_text(colour = .purecn.colors[["text"]],
                  size = base_size * 0.9, hjust = 0),
              plot.title = element_text(face = "bold", size = base_size * 1.1),
              plot.subtitle = element_text(colour = .purecn.colors[["text2"]],
                  size = base_size * 0.85),
              plot.title.position = "plot",
              legend.position = "top", legend.justification = "left",
              legend.title = element_text(size = base_size * 0.85,
                  colour = .purecn.colors[["text"]]),
              legend.text = element_text(size = base_size * 0.85),
              legend.margin = margin(0, 0, 0, 0),
              plot.margin = margin(8, 12, 6, 6))
    if (grid != "none") {
        th <- th + theme(panel.grid.major.y = element_line(
            colour = .purecn.colors[["grid"]], linewidth = 0.3))
    }
    if (grid == "xy") {
        th <- th + theme(panel.grid.major.x = element_line(
            colour = .purecn.colors[["grid"]], linewidth = 0.3))
    }
    th
}

# Title and subtitle shared by the solution plots
.plotTitle <- function(res, id, purity = NULL, ploidy = NULL) {
    sol <- res$results[[id]]
    if (is.null(purity)) purity <- sol$purity
    if (is.null(ploidy)) ploidy <- sol$ploidy
    sampleid <- res$input$sampleid
    paste(c(if (!is.null(sampleid) && length(sampleid) && !is.na(sampleid)) sampleid,
        if (length(res$results) > 1) paste0("solution ", id),
        sprintf("purity %.2f", purity), sprintf("ploidy %.2f", ploidy)),
        collapse = "  \u00b7  ")
}

.plotSubtitle <- function(sol, extra = NULL) {
    gof <- sol$GoF
    if (is.null(gof)) gof <- tryCatch(.getGoF(sol), error = function(e) NULL)
    paste(c(if (!is.null(gof) && length(gof) && !is.na(gof)) sprintf("GoF %.0f%%", 100 * gof),
        if (!is.null(sol$SNV.posterior$llik))
            sprintf("SNV log-likelihood %.0f", sol$SNV.posterior$llik),
        if (!is.null(sol$log.likelihood))
            sprintf("SCNA log-likelihood %.0f", sol$log.likelihood),
        extra,
        if (isTRUE(sol$flag) && length(sol$flag_comment) && !is.na(sol$flag_comment))
            paste("flagged:", tolower(sol$flag_comment))),
        collapse = "  \u00b7  ")
}

# Genome layout: chromosome order, cumulative offsets with small gaps, bands.
# chrs: chromosome names in display order; len: named chromosome lengths (bp).
.genomeLayout <- function(chrs, len) {
    len <- len[chrs]
    len[is.na(len)] <- 0
    if (length(chrs) > 1) {
        gap <- 0.004 * sum(len)
        off <- setNames(c(0, cumsum(len + gap)[-length(len)]), chrs)
    } else {
        off <- setNames(0, chrs)
    }
    list(chrs = chrs, offset = off,
         bands = data.frame(chr = chrs, x0 = off / 1e6, x1 = (off + len) / 1e6,
             mid = (off + len / 2) / 1e6,
             shade = seq_along(chrs) %% 2 == 1 & length(chrs) > 1),
         x = function(chr, pos) (off[as.character(chr)] + pos) / 1e6)
}

# Chromosomes in natural order, using the chr.hash of a PureCN result if available
.orderChromosomes <- function(chrs, chr.hash = NULL) {
    chrs <- unique(as.character(chrs))
    if (is.null(chr.hash)) chr.hash <- .getChrHash(chrs)
    o <- chr.hash$number[match(chrs, as.character(chr.hash$chr))]
    chrs[order(is.na(o), o, chrs)]
}

#' @importFrom ggplot2 geom_rect scale_x_continuous expansion
.genomeBands <- function(layout, fill = .purecn.colors[["band"]]) {
    b <- layout$bands[layout$bands$shade, , drop = FALSE]
    geom_rect(data = b, aes(xmin = .data$x0, xmax = .data$x1),
        ymin = -Inf, ymax = Inf, fill = fill,
        inherit.aes = FALSE)
}

.genomeScale <- function(layout, chr.label = NULL) {
    if (length(layout$chrs) == 1) {
        lab <- if (is.null(chr.label)) layout$chrs else chr.label
        if (!grepl("^chr", lab)) lab <- paste0("chr", lab)
        return(scale_x_continuous(name = paste(lab, "position (Mb)"),
            expand = expansion(mult = c(0.01, 0.06))))
    }
    scale_x_continuous(name = NULL, breaks = layout$bands$mid,
        labels = sub("^chr", "", layout$chrs),
        expand = expansion(mult = c(0.005, 0.03)))
}

# print ggplot objects or grobs; return them invisibly
#' @importFrom grid grid.newpage grid.draw
.printPlot <- function(p) {
    if (inherits(p, "ggplot")) {
        print(p)
    } else if (inherits(p, "grob") || inherits(p, "gtable")) {
        grid.newpage()
        grid.draw(p)
    }
    invisible(p)
}
