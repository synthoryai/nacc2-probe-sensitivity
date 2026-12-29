# NACC2 probe choice changes the direction of a paired tumor RNA comparison

[Study page](https://synthoryai.github.io/nacc2-probe-sensitivity/) · [Reproduction runs](https://github.com/synthoryai/nacc2-probe-sensitivity/actions/workflows/reproduce.yml)

## Abstract

**Background.** Microarray features assigned to the same gene can yield different estimates of tumor-associated expression.

**Methods.** We reanalyzed the deposited normalized expression matrix from 119 esophageal squamous cell carcinoma–adjacent normal tissue pairs in GSE53624. We compared paired tumor-minus-normal differences from feature 31569 with the within-patient median of four other platform features mapped to NACC2.

**Results.** Feature 31569 gave a median difference of +0.519, with higher tumor values in 89 of 119 pairs. The median of the four alternatives gave −0.811, with lower tumor values in 97 of 119 pairs. Each of the four alternatives also had a negative median individually.

**Conclusions.** Probe choice reversed the estimated direction in this cohort. The analysis reproduces a within-cohort sensitivity result. Transcript-specific regulation and the biological direction of total NACC2 expression require independent measurement.

## Reproduce

Run with Python 3.12 or later. The scripts use the standard library. A full run downloads about 355 MB from NCBI GEO and Ensembl. Each public file is checked against its SHA-256 digest.

```sh
python verify_mapping.py
python reproduce.py
python build_page.py
```

The first step uses the [Ensembl 113 cDNA reference](https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/cdna/) and the GPL18109 platform sequences. It keeps noncontrol 60-base probes that exactly match NACC2 (ENSG00000148411) in either orientation and excludes exact matches to other cDNA genes. The first probe is the lowest numeric feature ID. The mapping audit is saved as `output/mapping.json`.

The second step reconstructs patient pairs from sample titles and identifiers and emits `output/results.json` and `output/paired-probe-differences.csv`. It exits with an error if the input fingerprint, pairing, feature availability, medians or direction counts fail verification. The descriptive rule requires opposite median signs, absolute magnitudes of at least 0.50 and at least 70% of pairs agreeing with each direction. The four-probe result is computed within each patient before taking the cohort median. Calculations use the deposited normalized values with no additional transform.

The final step generates the page, table and plot. GitHub Actions runs all three steps from a fresh checkout, compares the rebuilt page against the published version and retains the two aggregate receipts. This independently reproduces the analysis of the deposited matrix. It does not reproduce upstream array normalization from raw intensities or provide validation in a new cohort.

## Sources

- [GSE53624 GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53624)
- [GPL18109 platform annotation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL18109)
- [Original cohort publication](https://pubmed.ncbi.nlm.nih.gov/24522499/)
