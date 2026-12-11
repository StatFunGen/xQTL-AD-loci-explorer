# Released tables - 20261210 build

Locus-level results for the candidate Alzheimer's disease loci in the 20261210
build (input list `build_inputs/20261028.2.inputs.csv`, the same inputs as the
20261102 build), produced by build_AD_locus_table.R. See the repository README
for how to regenerate them.

Every table here comes from the same build.

| file | contents |
|---|---|
| unified_AD_loci_xQTL_summary_20261210.xlsx | unified summary workbook: locus, gene and variant evidence across fine-mapping, colocalization, TWAS/MR and cTWAS, with evidence tiers T1-T6 |
| AD_loci_unified_cs95orColocs_Pval1e5_variant_level.csv.gz | one row per variant-locus: variants entering a locus through a 95% credible set or a colocalization, with per-variant GWAS summary columns. The file name is kept from earlier builds; this build applies no p-value filter |

Loci and locus names are the same as in the 20261102 build, so no name map is
included.

## Inclusion-score counts per locus

For each locus the workbook reports how many variants have a maximum inclusion
score above 0.1, above 0.01 and above 0.005. A variant's inclusion score is its
VCP, or its PIP when there is no VCP, or its SNP PP.H4 when there is neither.
Variants that join a credible set or colocalization set through LD extension
carry none of these values, so they have no inclusion score and count as not
passing any threshold.

## Not included here

xQTL_all_methods_overlap_with_AD_loci_unified_cs95orColocs_Pval1e5.csv.gz is the
long-form table with one row per variant-locus-method-context-gene. It exceeds
what a git repository can hold. It is on the AD Knowledge Portal (AD_xQTL_integration_summary,
syn69865823), or available on request: open an issue on this repository.

## Provenance

Derived from ADSP/NIAGADS study data. Use of the underlying controlled-access
resources is governed by their own data use terms.

Methods are as described for the 20261102 build (`../20261102/README.md`); see
`../README.md` for what differs between the builds.
