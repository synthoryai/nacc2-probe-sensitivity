# NACC2 probe choice changes the direction of a paired tumor RNA comparison

[Study page](https://synthoryai.github.io/nacc2-probe-sensitivity/) · [Reproduction runs](https://github.com/synthoryai/nacc2-probe-sensitivity/actions/workflows/reproduce.yml)

## Abstract

**Background.** Microarray features assigned to the same gene can yield different estimates of tumor-associated expression.

**Methods.** We reanalyzed the deposited normalized expression matrix from 119 esophageal squamous cell carcinoma–adjacent normal tissue pairs in GSE53624. We also checked the 60 pairs in the related GSE53622 series. We compared paired tumor-minus-normal differences from feature 31569 with the within-patient median of four other platform features mapped to NACC2.

**Results.** In GSE53624, probe 31569 had a median paired change of +0.519 and the other four probes had a combined median of −0.811. The summaries disagreed in 73/119 patients (70 higher on 31569 only, three higher on the other summary only). All five medians were negative in the related GSE53622 series. The summaries disagreed in just 8/60 patients there.

**Conclusions.** This is a within-series sensitivity finding from a planned check in a screen of 108 selected gene–tissue conflicts. The related series limits generalization. In both series, every tumor used Cy5 and every adjacent sample used Cy3. Tissue and dye effects cannot be separated. No conclusion about absolute transcript abundance or isoform switching follows from mapping alone.

## Measurement checks

All 179 tumors were labeled Cy5 and all adjacent samples Cy3. The original data cannot separate a probe-specific dye effect from tissue. The platform index yielded no further esophageal dye-swap series. We asked whether the negative direction of the four-probe summary recurred with gene-level RNA sequencing. The [analysis plan](RNA_PLAN.md), [paired roster](rna-roster.tsv) and [numerical report](docs/orthogonal.json) document this separate comparison.

| Paired ESCC series | Higher in tumor | Median log₂ difference | Simultaneous interval |
|---|---:|---:|---:|
| [GSE130078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130078) · CPM | 20/23 | +0.676 | +0.413 to +1.279 |
| [GSE149609](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149609) · TPM | 6/10 | +0.136 | −1.321 to +0.961 |
| [GSE213565](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213565) · FPKM | 5/10 | −0.096 | −1.274 to +1.124 |

The ten-pair intervals span the observed ranges. The −0.50 RNA margin cannot be transferred to normalized array units. Each donor contributes tumor minus paired non-tumor log₂(abundance + 1). The intervals use exact binomial order statistics with at least 95% simultaneous coverage. In GSE130078 the direction disagreed with the alternative probes and agreed with 31569. The smaller studies were inconclusive. This comparison cannot identify the source of the array discrepancy or determine which probe is accurate.

## Verification scope

The NACC2 example was selected from an internal 108-conflict sensitivity screen. This retrospective public analysis does not replay that selection. The [aggregate receipt](docs/evidence.json) covers two processed GEO matrices, both patient sign tables, probe medians and counts, and sequence matches. The automated rerun reuses Synthory code. Raw array normalization, independent investigators and new biological recruitment are outside this check. A green workflow indicator describes execution only.

## Reproduce

Run with Python 3.12 or later. The scripts use the standard library. A full run downloads about 420 MB from NCBI GEO and Ensembl. Each public file is checked against its SHA-256 digest.

```sh
git clone https://github.com/synthoryai/nacc2-probe-sensitivity.git
cd nacc2-probe-sensitivity
python -m venv .venv
. .venv/bin/activate
python reproduce.py
python -m unittest -v
python build_page.py
git diff --exit-code -- docs
```

The default command checks the [71-file manifest](inputs.json), including sizes and hashes. It first uses the [Ensembl 113 cDNA reference](https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/cdna/) and the GPL18109 platform sequences. It keeps noncontrol 60-base probes that exactly match NACC2 (ENSG00000148411) in either orientation and excludes exact matches to other cDNA genes. The first probe is the lowest numeric feature ID. The mapping audit is saved as `output/mapping.json`.

The second step reconstructs patient pairs from sample titles and identifiers for both series and writes `output/results.json` and two local paired tables. It exits with an error if the input fingerprint, pairing, feature availability, medians or direction counts fail verification. The descriptive rule requires a positive index median and negative alternative median, absolute magnitudes of at least 0.50 and at least 70% of pairs agreeing with each direction. The four-probe result is computed within each patient before taking the cohort median. Calculations use the deposited normalized values with no additional transform.

The same run then checks the frozen [RNA roster](rna-roster.tsv) and all 67 RNA files, verifies dye labels and audits all three RNA estimates. It checks sample, tissue, title and file identities against the fixed roster. It cannot re-establish recruitment histories. See the [RNA analysis plan](RNA_PLAN.md).

The local [report](#full-run-in-powershell) in `output/index.html` links to newly calculated `estimates.csv`, `evidence.json` and `orthogonal.json`. Keep the per-patient tables private. Only the aggregate outputs are published. The separate build uses the frozen references in `docs/`. GitHub Actions repeats the full run and rejects differences in the rebuilt article and [aggregate CSV](docs/estimates.csv).

## Mapping and sensitivity

All five probes match both ENST00000371753.5 and ENST00000277554.4 under the sequence rule. The orientation check identifies 102172 as reverse-complement. Excluding it in GSE53624 gives −0.694 for the three-probe summary (95/119 lower). This sensitivity is exploratory. The primary summary remains the within-patient median of four differences. Exact cDNA matching cannot prove binding specificity.

Run `python -m unittest -v` after building. Counts and paired cross-tabulations must agree exactly. Each median has absolute tolerance 1e−10. The publication step also compares the generated HTML and aggregate receipt byte for byte. The local per-patient tables are excluded from publication.

## Sources

We thank the participants, original investigators, NCBI GEO and Ensembl for these data. This Synthory reanalysis received internal computational checks and specialist AI review. It has not undergone external human peer review.

- [GSE53622 related GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53622)

- [GSE53624 GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53624)
- [GPL18109 platform annotation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL18109)
- [Original cohort publication](https://pubmed.ncbi.nlm.nih.gov/24522499/)

The [archived verification record](docs/verification.json) identifies the code, runner and evidence digest for the [successful run on 29 December 2026 UTC](https://github.com/synthoryai/nacc2-probe-sensitivity/actions/runs/52468145595). The Actions history lists later revisions separately.

## Full run in PowerShell

Use Python 3.12 or 3.13 with the standard library. Plan for several minutes, 2 GB free and 2 GB RAM with HTTPS access for approximately 420 MB of public inputs. Offline tests check the release only. These are planning estimates. No credentials are needed for the study downloads.

```powershell
git clone https://github.com/synthoryai/nacc2-probe-sensitivity.git
Set-Location nacc2-probe-sensitivity
python -m venv .venv
.\.venv\Scripts\python.exe reproduce.py
.\.venv\Scripts\python.exe -m unittest -v
.\.venv\Scripts\python.exe build_page.py
git diff --exit-code -- docs
Start-Process .\output\index.html
```

The terminal shows elapsed time and progress weighted by stage. Use `--plain` for a log. The recalculated report links to local CSV and JSON results. The separate `docs/` build is the public release. Check the revision and any local changes in the run receipt.

The [reference calculation](https://github.com/synthoryai/nacc2-probe-sensitivity/actions/runs/52599222007) ran at [446a7fa](https://github.com/synthoryai/nacc2-probe-sensitivity/tree/446a7fa7aa29686682b1442d5d015e568af686b8). For later commits, open [Actions](https://github.com/synthoryai/nacc2-probe-sensitivity/actions/workflows/reproduce.yml) and verify the full `reproduce` job at the matching revision.
