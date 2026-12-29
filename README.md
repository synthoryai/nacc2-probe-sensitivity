# NACC2 probe choice changes the direction of a paired tumor RNA comparison

[Study page](https://synthoryai.github.io/nacc2-probe-sensitivity/) · [Reproduction runs](https://github.com/synthoryai/nacc2-probe-sensitivity/actions/workflows/reproduce.yml)

## Abstract

**Background.** Microarray features assigned to the same gene can yield different estimates of tumor-associated expression.

**Methods.** We reanalyzed the deposited normalized expression matrix from 119 esophageal squamous cell carcinoma–adjacent normal tissue pairs in GSE53624. We compared paired tumor-minus-normal differences from feature 31569 with the within-patient median of four other platform features mapped to NACC2.

**Results.** In GSE53624, probe 31569 had a median paired change of +0.519 and the other four probes had a combined median of −0.811. The summaries disagreed in 73/119 patients (70 higher on 31569 only, three higher on the other summary only). All five medians were negative in the related GSE53622 series (60 pairs).

**Conclusions.** This is a within-series sensitivity finding from a planned check in a screen of 108 selected gene–tissue conflicts. The related series limits generalization. No conclusion about absolute transcript abundance or isoform switching follows from mapping alone.

## Measurement checks

All 179 tumors were labeled Cy5 and all adjacent samples Cy3. The original data cannot separate a probe-specific dye effect from tissue. The platform index yielded no further esophageal dye-swap series. We asked whether the negative direction of the four-probe summary recurred with gene-level RNA sequencing. The [analysis plan](RNA_PLAN.md), [paired roster](rna-roster.tsv) and [numerical report](docs/orthogonal.json) document this separate comparison.

| Paired ESCC series | Higher in tumor | Median log₂ difference | Simultaneous interval |
|---|---:|---:|---:|
| [GSE130078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130078) · CPM | 20/23 | +0.676 | +0.413 to +1.279 |
| [GSE149609](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149609) · TPM | 6/10 | +0.136 | −1.321 to +0.961 |
| [GSE213565](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213565) · FPKM | 5/10 | −0.096 | −1.274 to +1.124 |

Each donor contributes tumor minus paired non-tumor log₂(abundance + 1). The intervals use exact binomial order statistics with at least 95% simultaneous coverage. In GSE130078 the direction disagreed with the alternative probes and agreed with 31569. The smaller studies were inconclusive. This comparison cannot identify the source of the array discrepancy or determine which probe is accurate.

## Verification scope

The [aggregate receipt](docs/evidence.json) covers two processed GEO matrices, both patient sign tables, probe medians and counts, and sequence matches. The automated rerun reuses Synthory code. Raw array normalization, independent investigators and new biological recruitment are outside this check. A green workflow indicator describes execution only.

## Reproduce

Run with Python 3.12 or later. The scripts use the standard library. A full run downloads about 420 MB from NCBI GEO and Ensembl. Each public file is checked against its SHA-256 digest.

```sh
python verify_mapping.py
python reproduce.py
python orthogonal.py
python build_page.py
```

The first step uses the [Ensembl 113 cDNA reference](https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/cdna/) and the GPL18109 platform sequences. It keeps noncontrol 60-base probes that exactly match NACC2 (ENSG00000148411) in either orientation and excludes exact matches to other cDNA genes. The first probe is the lowest numeric feature ID. The mapping audit is saved as `output/mapping.json`.

The second step reconstructs patient pairs from sample titles and identifiers for both series and writes `output/results.json` and two local paired tables. It exits with an error if the input fingerprint, pairing, feature availability, medians or direction counts fail verification. The descriptive rule requires a positive index median and negative alternative median, absolute magnitudes of at least 0.50 and at least 70% of pairs agreeing with each direction. The four-probe result is computed within each patient before taking the cohort median. Calculations use the deposited normalized values with no additional transform.

The final step generates the page, table and plot. GitHub Actions runs all three steps from a fresh checkout, compares the rebuilt page against the published version and checks the committed aggregate receipt and retains both JSON outputs. This reruns the same analysis of the two deposited matrices. It does not reproduce upstream array normalization from raw intensities or provide validation in a new cohort.

## Mapping and sensitivity

All five probes match both ENST00000371753.5 and ENST00000277554.4 under the sequence rule. The orientation check identifies 102172 as reverse-complement. Excluding it in GSE53624 gives −0.694 for the three-probe summary (95/119 lower). This sensitivity is exploratory. The primary summary remains the within-patient median of four differences. Exact cDNA matching cannot prove binding specificity.

Run `python -m unittest -v` after building. Counts and paired cross-tabulations must agree exactly. Each median has absolute tolerance 1e−10. The publication step also compares the generated HTML and aggregate receipt byte for byte. The local per-patient tables are excluded from publication.

## Sources

- [GSE53622 related GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53622)

- [GSE53624 GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53624)
- [GPL18109 platform annotation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL18109)
- [Original cohort publication](https://pubmed.ncbi.nlm.nih.gov/24522499/)

The [archived verification record](docs/verification.json) identifies the code, runner and evidence digest for the [successful run on 29 December 2026 UTC](https://github.com/synthoryai/nacc2-probe-sensitivity/actions/runs/52468145595). The live badge follows subsequent changes.
