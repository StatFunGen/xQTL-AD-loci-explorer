#!/usr/bin/env Rscript
## Build the slim FAVOR variant annotation the Explorer shows on the Locus page.
## Display only: never used for loci, xQTL support, gene tiers or any count.
## Input : FAVOR annotation of the 20261102 variant list (AD_variants_20261102_Annotated.tsv;
##         first columns chr, pos, allele1, allele2 with alleles in alphabetical order, not ref/alt)
## Output: app/data_aux/favor_variant_annotations.csv.gz, one row per variant key chr:pos:allele_min:allele_max
## Usage : Rscript scripts/build_favor_annotations.R <annotated.tsv> [output.csv.gz]
suppressMessages(library(data.table))
a <- commandArgs(TRUE); if (!length(a)) stop("usage: build_favor_annotations.R <annotated.tsv> [output.csv.gz]")
out <- if (length(a) > 1) a[2] else "app/data_aux/favor_variant_annotations.csv.gz"
x <- fread(a[1], sep = "\t", quote = "", colClasses = "character")
## FAVOR writes empty values as the text "" (two quote marks); treat those, "." and NA as missing
blank <- function(v) { v <- gsub('^"|"$', "", v); v[v %in% c("", ".", "NA")] <- NA; v }
num <- function(v) suppressWarnings(as.numeric(blank(v)))
d <- x[, .(chr = sub("^chr", "", chr), pos = as.integer(pos), allele1, allele2,
           favor_found = blank(FAVOR_found) %in% "1", region = blank(FAVOR_genecode_comprehensive_category),
           cadd_phred = num(FAVOR_cadd_phred), verphcons = num(FAVOR_verphcons), gene = blank(FAVOR_genecode_comprehensive_info))]
## alleles ordered by byte value (radix sort), so the key does not depend on the locale
d[, key := paste(chr, pos, mapply(function(a, b) paste(sort(c(a, b), method = "radix"), collapse = ":"), allele1, allele2, USE.NAMES = FALSE), sep = ":")]
dup <- d[duplicated(key), key]
if (length(dup)) stop(length(dup), " duplicated variant keys, e.g. ", dup[1])
## gene symbols only: drop FAVOR transcript/HGVS detail and distances in parentheses, e.g. CNN2(ENST...:c.*177T>G) -> CNN2
clean_gene <- function(g) vapply(g, function(x) { if (is.na(x)) return(NA_character_)
  y <- unique(trimws(strsplit(gsub("\\([^)]*\\)", "", x), "[,;]")[[1]])); y <- y[nzchar(y)]
  if (length(y)) paste(y, collapse = ", ") else NA_character_ }, "", USE.NAMES = FALSE)
d[, gene := clean_gene(gene)]
d[favor_found == FALSE, `:=`(region = NA, cadd_phred = NA, verphcons = NA, gene = NA)]
fwrite(d[, .(key, favor_found, region, cadd_phred, verphcons, gene)], out)
cat("wrote", out, "\n")
cat("variants:", nrow(d), "| FAVOR matched:", sum(d$favor_found), "\n")
cat("coding (exonic or splicing):", sum(d$region %in% c("exonic", "splicing", "exonic;splicing")),
    "| CADD >= 20:", sum(d$cadd_phred >= 20, na.rm = TRUE), "| conservation missing:", sum(d$favor_found & is.na(d$verphcons)), "\n")
for (k in c("FAVOR_clnsig", "FAVOR_genehancer", "FAVOR_super_enhancer", "FAVOR_rdhs"))
  cat("not shown,", k, "real values:", sum(!is.na(blank(x[[k]]))), "\n")
