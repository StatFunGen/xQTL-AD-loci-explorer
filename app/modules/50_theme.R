# ---- ggplot theme ----------------------------------------------------------
g_theme <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major  = element_line(color = "#232a33", linewidth = 0.3),
        plot.background   = element_rect(fill = "#151b23", color = NA),
        panel.background  = element_rect(fill = "#151b23", color = NA),
        legend.background = element_rect(fill = "#151b23", color = NA),
        legend.key        = element_rect(fill = "#151b23", color = NA),
        legend.text       = element_text(color = "#c3c2b7"),
        legend.title      = element_text(color = MUTE),
        plot.title = element_text(color = INK, face = "bold", size = 13),
        axis.text  = element_text(color = MUTE),
        axis.title = element_text(color = MUTE))

# Compact row panel: no axes, category label in ink, value at the bar end.
# Used by the four supporting dashboard panels so they read as a readout
# rather than four competing charts.
rowbar <- function(d, fillcol = "#3987e5", pal = NULL) {
  d <- as.data.frame(d)
  if (!nrow(d)) return(NULL)
  d$lab <- factor(as.character(d$lab), levels = rev(as.character(d$lab)))
  p <- ggplot(d, aes(n, lab))
  p <- if (is.null(pal)) p + geom_col(fill = fillcol, width = 0.55)
       else p + geom_col(aes(fill = lab), width = 0.55) +
              scale_fill_manual(values = pal, guide = "none")
  p + geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.25,
                size = 3.1, colour = MUTE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.32))) +
    labs(x = NULL, y = NULL) + g_theme +
    theme(axis.text.x  = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.y  = element_text(colour = INK, size = 9.5),
          panel.grid   = element_blank(),
          plot.margin  = margin(4, 10, 2, 2))
}


# ---- bslib theme -----------------------------------------------------------

dk_theme <- function(on) {
  if (!isTRUE(on)) return(NULL)
  ggplot2::theme(
    plot.background   = ggplot2::element_rect(fill = "#15202a", colour = NA),
    panel.background  = ggplot2::element_rect(fill = "#15202a", colour = NA),
    legend.background = ggplot2::element_rect(fill = "#15202a", colour = NA),
    legend.key        = ggplot2::element_rect(fill = "#15202a", colour = NA),
    legend.box.background = ggplot2::element_rect(fill = "#15202a", colour = NA),
    text        = ggplot2::element_text(colour = "#e8eef2"),
    axis.text   = ggplot2::element_text(colour = "#95a5af"),
    axis.title  = ggplot2::element_text(colour = "#95a5af"),
    legend.text = ggplot2::element_text(colour = "#95a5af"),
    axis.line.x = ggplot2::element_line(colour = "#2b3a45"))
}

# ---- Home river (cell type -> assay -> evidence tier) ----------------------
.sk_data <- local({
  e <- parse_ctx_tokens(dat)
  if (is.null(e) || !nrow(e)) return(NULL)
  e <- e[!is.na(e$ctx) & !is.na(e$mod) & !is.na(e$tier), , drop = FALSE]
  # T6 is gene-level evidence only; the strip under the figure counts it instead
  e <- e[as.character(e$tier) != "6", , drop = FALSE]
  e$ctxf <- unname(CTX_FULL[e$ctx])
  keep <- c("eQTL", "sQTL", "pQTL", "mQTL")
  e$modg <- ifelse(e$mod %in% keep, e$mod, "other modalities")
  e$tierl <- paste0("T", e$tier)
  e
})

.g2l <- local({
  if (is.null(dat$gene) || is.null(dat$ADlocus)) return(NULL)
  d <- unique(data.frame(gene = as.character(dat$gene),
                         loc  = as.character(dat$ADlocus), stringsAsFactors = FALSE))
  d[!is.na(d$gene) & !is.na(d$loc), , drop = FALSE]
})

.sk_links <- function(e, scol, tcol) {
  key <- paste(e[[scol]], e[[tcol]], e$tierl, sep = "\r")
  sp <- split(seq_len(nrow(e)), key)
  do.call(rbind, lapply(names(sp), function(kk) {
    ix <- sp[[kk]]; pr <- strsplit(kk, "\r", fixed = TRUE)[[1]]
    gs <- unique(e$gene[ix])
    nl <- if (is.null(.g2l)) NA_integer_ else length(unique(.g2l$loc[.g2l$gene %in% gs]))
    data.frame(s = pr[1], t = pr[2], b = pr[3], Freq = length(ix),
               ng = length(gs), nl = nl, stringsAsFactors = FALSE)
  }))
}

# Display order of contexts in the flow figure and heatmap: bulk brain, the six
# brain cell types, then the three blood contexts. Display only; the records
# are unchanged.
SK_CTX_ORD <- c("bulk", "Exc", "Inh", "Ast", "Oli", "OPC", "Mic", "End", "Peri", "bMic", "bMono", "bMac")
SK_MOD_ORD <- c("eQTL", "sQTL", "pQTL", "mQTL", "other modalities")

.sk_nodes <- function(e) {
  ctxs  <- unname(CTX_FULL[SK_CTX_ORD]); ctxs <- ctxs[ctxs %in% e$ctxf]
  mods  <- SK_MOD_ORD[SK_MOD_ORD %in% e$modg]
  tiers <- TIER_SEQ[TIER_SEQ %in% e$tierl]
  tot <- c(vapply(ctxs,  function(x) sum(e$ctxf == x),  1L),
           vapply(mods,  function(x) sum(e$modg == x),  1L),
           vapply(tiers, function(x) sum(e$tierl == x), 1L))
  list(ctxs = ctxs, mods = mods, tiers = tiers, nodes = c(ctxs, mods, tiers), tot = tot,
       col = rep(c(1, 2, 3), c(length(ctxs), length(mods), length(tiers))))
}

# Links for one column pair, split by evidence tier and, when a node is
# selected, by whether each record passes through that node. Membership is
# read from the joint gene-context-modality records, so a highlighted
# modality -> tier ribbon holds exactly the records of the selected context.
.sk_links2 <- function(e, scol, tcol, hit) {
  key <- paste(e[[scol]], e[[tcol]], e$tierl, hit, sep = "\r")
  sp <- split(seq_len(nrow(e)), key)
  do.call(rbind, lapply(names(sp), function(kk) {
    ix <- sp[[kk]]; pr <- strsplit(kk, "\r", fixed = TRUE)[[1]]
    gs <- unique(e$gene[ix])
    nl <- if (is.null(.g2l)) NA_integer_ else length(unique(.g2l$loc[.g2l$gene %in% gs]))
    data.frame(s = pr[1], t = pr[2], b = pr[3], hit = pr[4] == "TRUE", Freq = length(ix),
               ng = length(gs), nl = nl, stringsAsFactors = FALSE)
  }))
}

home_river <- function(dark = FALSE, sel = NULL) {
  e <- .sk_data
  if (is.null(e) || !nrow(e)) return(NULL)
  N <- .sk_nodes(e); nodes <- N$nodes; tot <- N$tot
  if (!is.null(sel) && !sel %in% nodes) sel <- NULL
  hit <- if (is.null(sel)) rep(FALSE, nrow(e)) else (e$ctxf == sel | e$modg == sel | e$tierl == sel)
  idx <- stats::setNames(seq_along(nodes) - 1L, nodes)
  # fixed node positions so the order is deterministic: columns top to bottom
  # in display order, each node as tall as its record count
  pad <- 0.03
  ypos <- numeric(length(nodes))
  for (k in 1:3) {
    ii <- which(N$col == k); h <- tot[ii] / sum(tot[ii]) * (1 - pad * (length(ii) - 1))
    ypos[ii] <- cumsum(h) - h / 2 + pad * (seq_along(ii) - 1)
  }
  xpos <- c(0.001, 0.5, 0.999)[N$col]
  ncol <- c(unname(CTX_COL[SK_CTX_ORD])[unname(CTX_FULL[SK_CTX_ORD]) %in% N$ctxs],
            unname(ifelse(N$mods %in% names(QTL_COL), QTL_COL[N$mods], "#8794a0")), unname(conf_pal[N$tiers]))
  lab <- sprintf("%s (n = %s)", nodes, format(tot, big.mark = ",", trim = TRUE))
  L <- rbind(.sk_links2(e, "ctxf", "modg", hit), .sk_links2(e, "modg", "tierl", hit))
  L <- L[L$Freq > 0, , drop = FALSE]
  L <- L[order(match(L$s, nodes), match(L$t, nodes), match(L$b, TIER_SEQ), !L$hit), , drop = FALSE]
  a <- if (is.null(sel)) 0.38 else ifelse(L$hit, 0.85, 0.07)
  srccol <- ncol[match(L$s, nodes)]
  rgba <- mapply(function(h, al) { v <- grDevices::col2rgb(h)
    sprintf("rgba(%d,%d,%d,%.2f)", v[1], v[2], v[3], al) }, srccol, a, USE.NAMES = FALSE)
  ns <- tot[match(L$s, nodes)]; nt <- tot[match(L$t, nodes)]
  llab <- sprintf(paste0("<b>%s \u2192 %s</b>, tier %s%s<br>%s record%s: %.1f%% of the %s %s records, %.1f%% of the %s %s records",
                         "<br>%s gene%s across %s %s"),
                  L$s, L$t, L$b, ifelse(L$hit, paste0(" (records through ", sel, ")"), ""),
                  format(L$Freq, big.mark = ","), ifelse(L$Freq == 1, "", "s"),
                  100 * L$Freq / ns, format(ns, big.mark = ","), L$s,
                  100 * L$Freq / nt, format(nt, big.mark = ","), L$t,
                  format(L$ng, big.mark = ",", trim = TRUE), ifelse(L$ng == 1, "", "s"),
                  format(L$nl, big.mark = ",", trim = TRUE), ifelse(L$nl == 1, "locus", "loci"))
  head_ann <- function(x, txt, anc) list(x = x, y = 1.0, yshift = 14, xref = "paper", yref = "paper", text = paste0("<b>", txt, "</b>"),
    showarrow = FALSE, font = list(size = 13.5, color = XQ$navy, family = "Figtree, sans-serif"), xanchor = anc, yanchor = "bottom")
  plotly::plot_ly(type = "sankey", orientation = "h", arrangement = "fixed", textfont = list(family = "Figtree, sans-serif", size = 13, color = XQ$ink),
    node = list(label = lab, x = xpos, y = ypos, pad = 14, thickness = 16, color = ncol,
                line = list(color = ifelse(!is.null(sel) & nodes %in% sel, "#d9480f", "#ffffff"),
                            width = ifelse(!is.null(sel) & nodes %in% sel, 2, 0.5)),
                customdata = nodes,
                hovertemplate = "%{customdata}<br>%{value:,} records<extra></extra>"),
    link = list(source = unname(idx[L$s]), target = unname(idx[L$t]),
                value = L$Freq, color = rgba, label = llab, customdata = L$b,
                hovertemplate = "%{label}<extra></extra>")) %>%
    plotly::layout(font = list(family = "Figtree, sans-serif", size = 13, color = "#1b2a35"),
      margin = list(l = 8, r = 8, t = 52, b = 8),
      paper_bgcolor = "#ffffff", plot_bgcolor = "#ffffff",
      annotations = list(head_ann(0, "Context", "left"), head_ann(0.5, "Modality", "center"),
                         head_ann(1, "Evidence tier", "right"))) %>%
    plotly::config(displayModeBar = FALSE)
}

# Heatmap view of the same records: context x modality and context x tier.
# A cell is the number of records; 0 means no record in this release (the
# release does not say whether a combination was tested).
river_heat <- function() {
  e <- .sk_data; if (is.null(e) || !nrow(e)) return(NULL)
  N <- .sk_nodes(e)
  cm <- as.data.frame(table(ctx = factor(e$ctxf, N$ctxs), col = factor(e$modg, N$mods)), stringsAsFactors = FALSE)
  ct <- as.data.frame(table(ctx = factor(e$ctxf, N$ctxs), col = factor(e$tierl, N$tiers)), stringsAsFactors = FALSE)
  cm$panel <- "Context \u00d7 modality"; ct$panel <- "Context \u00d7 evidence tier"
  d <- rbind(cm, ct)
  d$ctx <- factor(d$ctx, rev(N$ctxs)); d$col <- factor(d$col, c(N$mods, N$tiers))
  d$panel <- factor(d$panel, c("Context \u00d7 modality", "Context \u00d7 evidence tier"))
  ggplot(d, aes(col, ctx, fill = ifelse(Freq > 0, Freq, NA))) +
    geom_tile(colour = "#ffffff", linewidth = 1.2) +
    geom_text(aes(label = Freq, colour = Freq > 0.55 * max(Freq)), size = 4.3, family = PLOT_FONT, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "#ffffff", `FALSE` = "#1b2a35")) +
    scale_fill_gradient(low = "#dff1f4", high = "#0f5f73", na.value = "#f6f8fa",
                        name = "Records", guide = guide_colourbar(barwidth = unit(140, "pt"), barheight = unit(8, "pt"))) +
    facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL) + theme_minimal(base_size = 13, base_family = PLOT_FONT) +
    theme(panel.grid = element_blank(), strip.text = element_text(size = 13.5, face = "bold", colour = "#1b2a35", hjust = 0),
          axis.text = element_text(size = 12.5, colour = "#33434f"), legend.position = "bottom",
          legend.title = element_text(size = 12.5, colour = "#1b2a35"), legend.text = element_text(size = 12),
          panel.spacing.x = unit(18, "pt"), plot.background = element_rect(fill = "#ffffff", colour = NA))
}

# ---- Trans circos ----------------------------------------------------------
TMOD_COL <- c(`Trans genes` = "#7b52ab", Transmap = "#3d6289", snRNA = "#2a78d6", pQTL = "#6250d6", glycoQTL = "#e34948",
              Hotspot = "#a8791b", `assay not recorded` = "#95a3ad")

trans_loci_choices <- local({
  if (is.null(trans_pairs) || !nrow(trans_pairs)) return(character(0))
  t <- unique(trans_pairs[, c("ADlocus", "tgt")])
  v <- sort(table(t$ADlocus), decreasing = TRUE)
  stats::setNames(names(v), sprintf("%s  (%d distal gene%s)", names(v), as.integer(v), ifelse(as.integer(v) == 1, "", "s")))
})

# Which targets get a name on the rim. Every target is drawn as an arc; only
# `top` are labelled so the names stay legible. Targets with more supporting
# trans pairs are named first; among tied targets the names are spread evenly
# along the genome (every k-th target in chromosome order), so labels do not
# pile onto the first chromosomes when all targets are tied.
trans_label_set <- function(lp, top) {
  tg <- lp[!duplicated(as.character(lp$tgt)), c("tgt", "tgt_chr", "tgt_pos")]
  tg$n <- as.integer(table(as.character(lp$tgt))[as.character(tg$tgt)])
  tg <- tg[order(-tg$n, match(as.character(tg$tgt_chr), CHR_ORD), tg$tgt_pos, as.character(tg$tgt)), ]
  if (is.null(top) || nrow(tg) <= top) return(as.character(tg$tgt))
  keep <- character(0)
  for (k in sort(unique(tg$n), decreasing = TRUE)) {
    grp <- as.character(tg$tgt[tg$n == k]); room <- top - length(keep)
    if (room <= 0) break
    keep <- c(keep, if (length(grp) <= room) grp else grp[unique(round(seq(1, length(grp), length.out = room)))])
  }
  keep
}

trans_chord <- function(loc, top = 40) {
  lp <- trans_pairs[trans_pairs$ADlocus == loc, , drop = FALSE]
  lab_set <- if (nrow(lp)) trans_label_set(lp, top) else character(0)
  circos.clear()
  if (!nrow(lp)) { plot.new(); text(.5, .5, "No distal targets for this locus"); return(invisible()) }
  ch <- chr_offsets[match(CHR_ORD, as.character(chr_offsets$chr)), , drop = FALSE]
  src_ch <- as.character(lp$src_chr[1]); src_pos <- lp$src_pos[1]
  tg <- unique(lp[, c("tgt", "tgt_chr", "tgt_pos")])
  tg <- tg[!is.na(tg$tgt) & nzchar(as.character(tg$tgt)), , drop = FALSE]
  ntg <- length(lab_set); lcex <- if (ntg <= 20) 0.9 else 0.74
  par(mar = c(0.1, 0.1, 1.6, 0.1), family = PLOT_FONT)
  circos.par(gap.degree = 2.2, start.degree = 90, cell.padding = c(0, 0, 0, 0),
             track.margin = c(0.004, 0.004), points.overflow.warning = FALSE,
             canvas.xlim = c(-1.02, 1.02), canvas.ylim = c(-1.02, 1.02))
  circos.initialize(factors = factor(CHR_ORD, levels = CHR_ORD),
                    xlim = cbind(rep(0, nrow(ch)), ch$len))
  tgl <- tg[as.character(tg$tgt) %in% lab_set, , drop = FALSE]
  labs <- rbind(
    data.frame(s = as.character(tgl$tgt_chr), x = tgl$tgt_pos,
               l = as.character(tgl$tgt), stringsAsFactors = FALSE),
    data.frame(s = src_ch, x = src_pos, l = as.character(lp$src[1]), stringsAsFactors = FALSE))
  labs <- labs[labs$s %in% CHR_ORD, , drop = FALSE]
  if (exists("circos.labels") && nrow(labs)) {
    circos.labels(sectors = labs$s, x = labs$x, labels = labs$l, cex = lcex,
                  side = "outside", niceFacing = TRUE, col = c(rep("#1b2a35", nrow(labs) - 1), "#c2410c"),
                  font = c(rep(1, nrow(labs) - 1), 2), line_col = "#aab4bc", connection_height = mm_h(6))
  }
  circos.track(ylim = c(0, 1), bg.border = NA, track.height = 0.085,
    panel.fun = function(x, y) {
      s <- CELL_META$sector.index
      circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1,
                  col = if (s == src_ch) "#f7e3da" else "#eceff2",
                  border = if (s == src_ch) "#da532c" else "#d3d9de", lwd = 0.7)
      if (s == src_ch) {
        hw <- 6e6
        circos.rect(max(0, src_pos - hw), 0, min(CELL_META$xlim[2], src_pos + hw), 1,
                    col = "#da532c", border = NA)
      }
      circos.text(CELL_META$xcenter, 0.5, s, cex = if (CELL_META$xrange > 6e7) 0.78 else 0.62, col = if (s == src_ch) "#7c2d12" else "#33434f",
                  facing = "inside", niceFacing = TRUE)
    })
  for (i in seq_len(nrow(lp))) {
    if (!(as.character(lp$src_chr[i]) %in% CHR_ORD)) next
    if (!(as.character(lp$tgt_chr[i]) %in% CHR_ORD)) next
    md <- as.character(lp$modality[i])
    cl <- if (md %in% names(TMOD_COL)) TMOD_COL[[md]] else "#95a3ad"
    circos.link(as.character(lp$src_chr[i]), lp$src_pos[i],
                as.character(lp$tgt_chr[i]), lp$tgt_pos[i],
                col = grDevices::adjustcolor(cl, alpha.f = 0.62), lwd = 1.6)
  }
  title(main = sprintf("Trans targets of %s: %d drawn, %d named", loc, nrow(tg), nrow(tgl)),
        cex.main = 1.15, col.main = "#1b2a35", font.main = 2, line = 0.2)
  present <- intersect(names(TMOD_COL), unique(as.character(lp$modality)))
  if (length(present))
    legend("bottomleft", legend = present, fill = unname(TMOD_COL[present]),
           border = NA, bty = "n", cex = 0.95, text.col = "#33434f")
  circos.clear()
}
