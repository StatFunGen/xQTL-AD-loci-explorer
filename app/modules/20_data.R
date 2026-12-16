# ---- load & coerce ---------------------------------------------------------
dat <- read_csv("data.csv", show_col_types = FALSE)
dat <- dat %>% mutate(
  chr            = suppressWarnings(as.integer(chr)),
  # 214 rows carry no GWAS p-value. Without an explicit level they become NA
  # and the significance filter drops them even with every box ticked - the
  # same trap the tier column had. "no p-value" is not a claim of ns.
  significance   = factor(
    ifelse(is.na(significance) | !nzchar(trimws(as.character(significance))),
           NO_P, as.character(significance)),
    levels = c("genome wide","suggestive","ns", NO_P)),
  # Every gene the upstream classifier sees lands in T1-T6. Only variant rows
  # with no xQTL target gene at all lack a tier; give them an explicit level
  # so factor() does not turn them into NA and the tier filter keeps them.
  top_confidence = factor(
    # T6 is a real tier (CL6 in the upstream classifier: TWAS-only support).
    # Only rows with no xQTL target gene at all are left without a tier;
    # those get NO_GENE, which is not a tier label.
    ifelse(is.na(top_confidence) | !nzchar(trimws(as.character(top_confidence))),
           ifelse(is.na(gene) | !nzchar(trimws(as.character(gene))), NO_GENE, NO_TIER),
           as.character(top_confidence)),
    levels = c("T1","T2","T3","T4","T5","T6", NO_TIER, NO_GENE)),
  across(c(twas_sig, mr_sig, ctwas_sig, has_trans, all_of(ct_cols)), as.logical)
)

# Gene-level TWAS / MR / cTWAS significance per AD locus, from the released summary
# workbook (scripts/gene_evidence_from_release.py). data.csv carries these flags per
# variant row, and a gene's significant contexts often sit on rows the app does not
# show, so genes such as BIN1 read "not recorded" although the release marks them
# significant. A TRUE in the release wins; otherwise the row keeps its own value, so
# "tested, not significant" and "not recorded" stay distinct.
local({
  f <- file.path("data_aux", "gene_evidence.csv")
  if (!file.exists(f)) return(invisible())
  ge <- read_csv(f, show_col_types = FALSE)
  k  <- match(paste(dat$ADlocus, dat$gene), paste(ge$ADlocus, ge$gene))
  up <- function(cur, rel) { rel <- as.logical(rel[k]); ifelse(!is.na(rel) & rel, TRUE, cur) }
  dat$twas_sig  <<- up(dat$twas_sig,  ge$twas)
  dat$mr_sig    <<- up(dat$mr_sig,    ge$mr)
  dat$ctwas_sig <<- up(dat$ctwas_sig, ge$ctwas)
})

# precompute the cell-type dot column once (static per row)
# top_confidence is defined as the gene's MAXIMUM confidence level, but the source
# table populates it only on the row where the tier was determined, leaving the
# gene's other rows blank. Without propagating it, a T1 gene such as CR1 or BIN1
# displays as untiered on a subset of its variants. Carry each gene's best tier
# across all of its rows; genes with no tier anywhere keep the NO_TIER label.
.lv <- levels(dat$top_confidence)
.best <- dat %>%
  filter(!is.na(gene), !top_confidence %in% c(NO_TIER, NO_GENE)) %>%
  group_by(gene) %>%
  summarise(.best_tier = .lv[min(as.integer(top_confidence))], .groups = "drop")
dat <- dat %>%
  left_join(.best, by = "gene") %>%
  mutate(top_confidence = factor(
           ifelse(is.na(.best_tier), as.character(top_confidence), .best_tier),
           levels = .lv)) %>%
  select(-.best_tier)

chr <- intToUtf8
q <- function() intToUtf8(34)
ct_short <- abbreviate(ct_labels, minlength = 3L, named = FALSE)
dot_html_row <- function(i) {
  on <- which(vapply(ct_cols, function(cc) isTRUE(dat[[cc]][i]), logical(1)))
  if (!length(on)) return(paste0(chr(60), "span aria-label=", q(), "No cell type recorded", q(),
    " style=", q(), "color:#cbd5e1", q(), chr(62), "&mdash;", chr(60), "/span", chr(62)))
  paste(sprintf(
    paste0(chr(60), "span class=", q(), "ctpill", q(), " title=", q(), "%s", q(),
           " aria-label=", q(), "%s", q(), " style=", q(),
           "background:%s22;border:1px solid %s;color:#233947", q(), chr(62), "%s",
           chr(60), "/span", chr(62)),
    ct_labels[on], ct_labels[on], ct_colors[on], ct_colors[on], ct_short[on]), collapse = "")
}
dat$ct_dots <- vapply(seq_len(nrow(dat)), dot_html_row, character(1))

# choices
loci  <- sort(unique(dat$ADlocus))
genes <- sort(unique(na.omit(dat$gene)))

# ---- headline counts, derived from the data --------------------------------
# These used to be hardcoded May-2026 figures (183 loci / 410 genes / 145 T1-T4
# and a fixed tier table) and silently went stale when the data was rebuilt for
# the 221-locus release. Derive them from `dat` for the same reason the build
# stamp is derived: the narrative must not be able to contradict the table.
.gt      <- unique(dat[!is.na(dat$gene) & dat$gene != "", c("gene","top_confidence")])
# one row per gene: keep its best tier, so a gene listed under two tiers is counted once
.gt      <- .gt[order(match(as.character(.gt$top_confidence), c("T1","T2","T3","T4","T5","T6"))), , drop = FALSE]
if (anyDuplicated(.gt$gene[!is.na(.gt$top_confidence)]))
  warning("some genes have more than one top_confidence; counting each gene once at its best tier")
.gt      <- .gt[!duplicated(.gt$gene), , drop = FALSE]
tier_n   <- table(factor(as.character(.gt$top_confidence),
                         levels = c("T1","T2","T3","T4","T5","T6")))
TIERN    <- function(k) format(as.integer(tier_n[[k]]), big.mark = ",")
n_t1_t5  <- sum(as.integer(tier_n[c("T1","T2","T3","T4","T5")]))
n_t1_t6  <- sum(as.integer(tier_n[c("T1","T2","T3","T4","T5","T6")]))
n_t6    <- sum(as.integer(tier_n[c("T6")]))
n_t1_t4  <- sum(as.integer(tier_n[c("T1","T2","T3","T4")]))
n_loci_total <- length(loci)
# rows in the released variant-level table, counted from the file the Download tab serves
N_VAR_RELEASE <- local({
  f <- "downloads/AD_locus_variants_release.csv.gz"
  n <- if (file.exists(f)) tryCatch(nrow(readr::read_csv(f, col_select = 1, show_col_types = FALSE, progress = FALSE)), error = function(e) NA_integer_) else NA_integer_
  if (is.na(n)) warning("could not count rows in ", f, "; the Download tab will show no row count")
  if (is.na(n)) "" else format(n, big.mark = ",")
})
n_loci_qtl   <- length(unique(dat$ADlocus[!is.na(dat$gene) & dat$gene != ""]))

# FAVOR variant annotation for the Locus page table. Display only: never used for loci, support, tiers or counts.
# Built by scripts/build_favor_annotations.R; key is chr:pos plus the two alleles in byte order (radix sort, not ref/alt).
FAVOR <- local({
  f <- file.path("data_aux", "favor_variant_annotations.csv.gz")
  if (!file.exists(f)) { warning("no FAVOR annotation file; the Locus page shows no annotation columns"); return(NULL) }
  a <- readr::read_csv(f, show_col_types = FALSE, progress = FALSE, col_types = readr::cols(key = "c", favor_found = "l",
    region = "c", cadd_phred = "d", verphcons = "d", gene = "c"))
  if (anyDuplicated(a$key)) stop("duplicated variant keys in ", f)
  a
})
favor_key <- function(vid) vapply(strsplit(sub("^chr", "", as.character(vid)), ":", fixed = TRUE), function(p)
  if (length(p) < 4) NA_character_ else paste(p[1], p[2], paste(sort(p[3:4], method = "radix"), collapse = ":"), sep = ":"), "")
favor_lookup <- function(vid) if (is.null(FAVOR)) NULL else FAVOR[match(favor_key(vid), FAVOR$key), , drop = FALSE]
FAVOR_CODING <- c("exonic", "splicing", "exonic;splicing")
if (!is.null(FAVOR)) local({ k <- unique(favor_key(dat$variant_ID))
  message(sprintf("FAVOR: %d of %d app variants annotated; %d not in the FAVOR file", sum(k %in% FAVOR$key[FAVOR$favor_found]), length(k), sum(!k %in% FAVOR$key))) })
favor_cols <- function(tb, fa) {
  if (is.null(fa)) return(tb)
  ok <- fa$favor_found %in% TRUE; esc <- htmltools::htmlEscape; dash <- "\u2014"
  tb$Region <- ifelse(ok, ifelse(is.na(fa$region), dash, esc(fa$region)), '<span style="opacity:.6">not annotated</span>')
  tb$CADD <- ifelse(ok, round(fa$cadd_phred, 1), NA_real_)
  tb$Conservation <- ifelse(ok & !is.na(fa$verphcons), sprintf('<span title="vertebrate phastCons %.3f">%s</span>', fa$verphcons,
    ifelse(fa$verphcons > 0.5, "High", "Low")), dash)
  tb$`GENCODE gene` <- ifelse(ok & !is.na(fa$gene), esc(fa$gene), dash)
  tb
}


# ---- release fingerprint ----------------------------------------------------
# md5 of every data file the app reads. Plot caches are keyed on it, so a new
# release can never be drawn from figures cached for the previous one.
RELEASE_FP <- local({
  f <- c("data.csv", "transmap_pairs.csv", "gene_positions.csv", "data_dictionary.csv",
         sort(list.files("data_aux", full.names = TRUE)))
  f <- f[file.exists(f)]
  paste(unname(tools::md5sum(f)), collapse = "")
})
