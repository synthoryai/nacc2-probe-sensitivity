"""Generate the public research page from a verified aggregate receipt."""

import json
from pathlib import Path
from reproduce import check, PROBES

ROOT = Path(__file__).resolve().parent
REPO = "https://github.com/synthoryai/nacc2-probe-sensitivity"
data = json.loads((ROOT / "output/results.json").read_text(encoding="utf8"))
check(data)
index, related = data["GSE53624"], data["GSE53622"]
rows, other = index["comparisons"], related["comparisons"]
mapping = json.loads((ROOT / "output/mapping.json").read_text(encoding="utf8"))
assert tuple(mapping["unique_probes"]) == PROBES
assert [p for p in PROBES if set(mapping["transcript_matches"][p].values()) == {"reverse complement"}] == ["102172"]
assert index["descriptive_reversal_criterion_met"] and not related["descriptive_reversal_criterion_met"]
assert all(other[k]["median"] < 0 for k in PROBES)
assert all(rows[k]["median"] < 0 for k in PROBES[1:])
def pretty(v):
    return f"{v:+.3f}".replace("-", "−")

first, four, three = (rows[k] for k in ("31569","other_four","same_orientation"))
n, n2 = first["n"], other["31569"]["n"]
signs=index["paired_signs"]
switched=signs["higher_lower"]+signs["lower_higher"]
tx=" and ".join(sorted(mapping["transcript_matches"]["31569"]))
evidence = ROOT / "docs" / "evidence.json"
payload = dict(analysis=data, mapping=mapping, absolute_median_tolerance=1e-10,
               count_tolerance=0, starting_point="Deposited normalized GEO matrices")
evidence.write_bytes((json.dumps(payload,indent=2,sort_keys=True)+"\n").encode())
labels = [*PROBES, "other_four"]
names = {key: key if key != "other_four" else "Other four" for key in labels}
figure, table = [], []
for tick in range(-4, 4):
    x = 420 + tick * 70
    color = "#67796d" if tick == 0 else "#e4e5dc"
    figure.append(f'<path d="M{x} 18v283" stroke="{color}"/><text x="{x}" y="326" text-anchor="middle">{tick/4:g}</text>')
for row_index, key in enumerate(labels):
    val = rows[key]
    value = val["median"]
    y = 39 + row_index * 43 + (27 if row_index == 5 else 0)
    col = "#286854" if value > 0 else "#a84c2b"
    end = 420 + value * 280
    anchor = "start" if value > 0 else "end"
    v = f"{value:+.3f}".replace("-", "−")
    figure.append(f'<text x="6" y="{y+5}">{names[key]}</text><rect x="{min(end,420):.2f}" y="{y-10}" width="{abs(value)*280:.2f}" height="20" rx="2" fill="{col}"/><text x="{end + (8 if value>0 else -8):.2f}" y="{y+5}" text-anchor="{anchor}" fill="{col}" font-weight="bold">{v}</text>')
    table.append(f'<tr><th scope="row">{names[key]}</th><td>{v}</td><td>{val["higher"]}</td><td>{val["lower"]}</td></tr>')

page = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>NACC2 and probe choice in paired esophageal tumors · Synthory</title>
<meta name="description" content="A reproducible analysis of all @N@ tumor–normal pairs in GSE53624. See how the direction of the NACC2 contrast depends on the selected array probes.">
<style>
*{box-sizing:border-box}body{background:#f8f7f1;color:#202722;margin:0;font:17px/1.55 Arial,sans-serif}
header,footer,main{width:min(91%,838px);margin:auto}header,footer{display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:12px;padding:20px 0;font-size:14px}header{border-bottom:1px solid #ced1c5}header b{font:600 27px Georgia,serif;letter-spacing:-1px}a{color:#286350;text-underline-offset:.2em}a:hover{color:#994329}
h1,h2{font:normal 31px/1.1 Georgia,serif;letter-spacing:-.03em;text-wrap:balance}
h1{font-size:clamp(35px,5vw,54px);margin:13px 0 21px}h2{margin:37px 0 16px}
.kicker{font:bold 12px/1.5 Arial,sans-serif;color:#984328;text-transform:uppercase;letter-spacing:.1em;margin-top:42px}
.tags{display:flex;flex-wrap:wrap;gap:7px}.tags span{font-size:13px;line-height:1.45;border:1px solid #c8d6cb;border-radius:20px;padding:4px 11px;color:#295c4b;background:#eef2e9}
.abstract{margin:30px 0;padding:25px clamp(16px,4vw,32px);background:#eeede5;border-radius:8px}
.abstract h2{margin:0 0 16px}.abstract p{margin:10px 0;font:19px/1.52 Georgia,serif}.abstract strong{font:600 14px Arial,sans-serif;color:#285d4e;margin-right:7px}
figure{margin:20px 0 25px;background:#fffef9;border:1px solid #ddded4;border-radius:8px;padding:16px 15px}
svg{display:block;width:100%;font:16px Arial,sans-serif}figcaption,footer{color:#505e54;font-size:14px}
table{width:100%;border-collapse:collapse;text-align:right;font:15px Arial,sans-serif;font-variant-numeric:tabular-nums}
th,td{padding:12px 7px;border-bottom:1px solid #d4d6c9}th:first-child{text-align:left}thead,tbody tr:last-child{background:#edeee5}
pre{background:#20382f;color:white;padding:18px;border-radius:6px;overflow-x:auto;line-height:1.7;font-size:15px}
footer{margin-top:50px;border-top:1px solid #ced1c5}li{margin:.5em 0}p{margin:12px 0}ul{padding-left:20px}
@media(max-width:540px){table{font-size:13px}th,td{padding:10px 4px}.abstract p{font-size:17px}figure{padding:9px}svg{font-size:19px}}

.evidence{margin:22px 0;padding:16px 20px;border-left:3px solid #2d6356;background:#e7eee7;font-size:15px}
.evidence a{display:inline-block;margin:6px 14px 0 0}.evidence img{vertical-align:middle;max-width:100%}
.splitbar{display:flex;overflow:hidden;border-radius:3px;height:26px;margin:8px 0 15px}
.splitbar i{background:#2d6356}.splitbar i:first-child{background:#984328}
.splitlabel{display:flex;justify-content:space-between;gap:12px;font-size:14px}
.note{font-size:14px;color:#505e54}.numbers{font-variant-numeric:tabular-nums}
thead th{vertical-align:bottom}.abstract p{line-height:1.44}
@media(max-width:520px){.splitlabel{font-size:13px}th:first-child{max-width:124px}.evidence{padding:12px}}
.rnatable td:last-child{width:30%}.rnatable tr:last-child{background:transparent}.rnatable th[scope=row]{font-weight:400}
@media(max-width:480px){.rnatable table{font-size:12px}.rnatable td,.rnatable th{padding:8px 3px}.rnatable .note{font-size:11px}}
</style>
</head>
<body>
<header><b>Synthory</b><a href="@REPO@">View on GitHub ↗</a></header>
<main>
<div class="kicker">Esophageal cancer · GSE53624 · @N@ patients</div>
<h1>Probe choice reverses the NACC2 tumor–normal contrast</h1>
<div class="tags" aria-label="Topics"><span>Cancer biology</span><span>Method improvement</span><span>Reproducibility</span><span>Practical research use</span></div>
<section class="abstract">
<h2>Abstract</h2>
<p><strong>Background</strong>Microarray probes assigned to the same gene may yield different estimates of tumor-associated RNA expression.</p>
<p><strong>Methods</strong>We analyzed tumor and adjacent normal tissue from @N@ patients with esophageal squamous cell carcinoma. We identified five probes that matched NACC2 in Ensembl release 113. For each patient, we compared the tumor-minus-normal difference for the first probe in numeric order with the median difference for the other four. We checked dye assignment in both array series and examined gene-level RNA sequencing in three additional paired cohorts.</p>
<p><strong>Results</strong>@RESULT@</p>
<p><strong>Conclusions</strong>Probe choice changed the estimated direction in GSE53624. In the related GSE53622 series, all five median differences were negative. Dye and tissue were confounded in both series. In the largest RNA-seq series, 20 of 23 tumors had higher NACC2. Neither smaller series resolved the direction.</p>
</section>
<div class="evidence"><b>Array reproduction</b> · Two public series · @TOTAL@ pairs<br>
<a href="@REPO@/actions/workflows/reproduce.yml"><img alt="Latest automated rerun status" src="@REPO@/actions/workflows/reproduce.yml/badge.svg?branch=main"></a>
<a href="evidence.json">Numerical receipt</a><a href="verification.json">Archived array verification</a><a href="@REPO@/actions/runs/52468145595">Original array rerun</a><a href="@REPO@/blob/main/reproduce.py">Check the code</a><br>
The archived verification covers the original array analysis. The current workflow also checks the <a href="orthogonal.json">dye and RNA-seq results</a>.</div>
<h2>When did the two summaries disagree?</h2>
@SIGN@
<h2>Does the reversal recur?</h2>
@COMPARE@
<h2>GSE53624 · The five probes</h2>
<figure>
<svg viewBox="0 0 650 350" role="img" aria-labelledby="ft fd" xmlns="http://www.w3.org/2000/svg">
<title id="ft">Median tumor-minus-normal differences for five probes and the four-probe summary</title>
<desc id="fd">Only probe 31569 shows a positive median. The table gives all estimates and counts.</desc>
<path d="M6 239H644" stroke="#c2c8bc" stroke-dasharray="3 4"/>
@FIGURE@
</svg>
<figcaption>Median paired difference in normalized array units. Positive values indicate higher signal in tumor tissue. The last row summarizes the other four probes within each patient before taking the cohort median.</figcaption>
</figure>
<table aria-label="Median differences and number of pairs with higher or lower tumor values">
<thead><tr><th scope="col">Probe</th><th scope="col">Median</th><th scope="col">Higher</th><th scope="col">Lower</th></tr></thead>
<tbody>@TABLE@</tbody></table>
<h2>What the probe sequences establish</h2>
<p>@MAPPING@</p><p>Exact matches in this cDNA reference cannot distinguish these two annotated transcripts. They also cannot establish strand-specific binding or rule out partial matches, low signal or other assay effects. Independent transcript measurements and assay controls would help separate those explanations.</p>
<section id="dye-check">
<h2>Could the dyes explain the discrepancy?</h2>
<p>In <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53624">GSE53624</a> and <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53622">GSE53622</a>, the deposited labels assign Cy5 to every tumor and Cy3 to every adjacent sample across <a href="orthogonal.json">179 pairs</a>. A common dye offset would shift all probes together. A probe-specific dye effect could change the comparison between probes. These assignments prevent a separate estimate of that effect.</p>
<p>The <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL18109">platform index</a> provided no further esophageal series with the same probes and reversed dye assignments. GSE53625 combines the original series. A technical dye swap on the same paired RNA would directly test whether the discrepancy follows the dye.</p>
</section>
<section id="rna-seq">
<h2>What does RNA sequencing show?</h2>
<p>The largest series showed higher tumor NACC2, consistent in sign with probe 31569 in GSE53624. The other two intervals include both directions. The negative four-probe summary did not generalize across these cohorts.</p>
<div class="rnatable"><table aria-label="Paired gene-level NACC2 RNA sequencing results"><thead><tr><th scope="col">Series</th><th scope="col">Higher in tumor</th><th scope="col">Median</th><th scope="col">Interval</th></tr></thead><tbody>@RNA@</tbody></table></div>
<p class="note">Each difference is tumor minus paired non-tumor log₂(abundance + 1). We computed CPM from assigned gene counts and used deposited TPM or FPKM elsewhere. The three distribution-free median intervals have at least 95% simultaneous coverage. Units differ across studies. We did not pool them.</p>
<p>The <a href="@REPO@/blob/main/RNA_PLAN.md">analysis plan</a> asked whether a decrease of at least 0.50 log₂ units recurred. GSE130078 excluded that decrease. Both ten-pair studies were inconclusive. Using +0.1 in place of +1 preserved the three median signs. See the <a href="orthogonal.json">estimates and dye counts</a> and <a href="@REPO@/blob/main/rna-roster.tsv">sample roster and input hashes</a>.</p>
<p>RNA sequencing removes the two-color labeling step while changing patients, sample composition and quantification. Gene-level agreement in one cohort cannot establish probe accuracy, isoform regulation or the contribution of dye to the original discrepancy.</p>
</section>
<h2>Practical research use</h2>
<p>We identified this example in a planned sensitivity screen of 108 selected gene–tissue conflicts. The frequency of reversals in that selected set cannot estimate prevalence across genes.</p>
<p>When a gene has several plausible probes, report their individual contrasts before interpreting a single gene-level direction. This example shows how a choice of probe can change the interpretation for the same patients.</p>
<p>The descriptive reversal rule required a positive index median and a negative alternative median, an absolute median of at least 0.50 for both summaries and at least 70% of pairs agreeing with each direction. GSE53624 met the rule. GSE53622 did not. These comparisons cannot identify which probe best represents total NACC2 RNA.</p>
<h2>Reproduce the analysis</h2>
<p><a href="@REPO@/actions/workflows/reproduce.yml">Check the GitHub Actions run</a> or <a href="@REPO@/archive/refs/heads/main.zip">download the code</a>. The first run downloads about 420 MB. From the extracted directory, run the following with Python 3.12 or later.</p>
<pre><code>python verify_mapping.py
python reproduce.py
python orthogonal.py
python build_page.py</code></pre>
<p>The scripts verify the public inputs by checksum, recover the five probes, match tissue pairs by patient identifier and rebuild the table and plot. The array analysis uses deposited normalized values without further transformation. This reproduces the analysis of both deposited series. The original raw array normalization is outside its scope. Counts must match exactly and median differences within 10⁻¹⁰ normalized units. The separate RNA-seq step verifies all 67 RNA-seq inputs and recomputes the paired changes.</p>
<h2>Data and references</h2>
<ul>
<li><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53624">GSE53624</a> · @SAMPLES@ tissue profiles</li>
<li><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53622">GSE53622</a> · @SAMPLES2@ profiles from the related series</li>
<li><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL18109">GPL18109</a> · Array probe sequences</li>
<li><a href="https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/cdna/">Ensembl release 113</a> · Human cDNA reference</li>
<li><a href="https://pubmed.ncbi.nlm.nih.gov/24522499/">Li et al. Gut. 2014.</a> · Original cohort publication</li>
</ul>
</main>
<footer><span>Synthory Research</span><a href="@REPO@/blob/main/reproduce.py">Analysis code ↗</a></footer>
</body></html>
"""
extension=json.loads((ROOT/'output/orthogonal.json').read_text())
series=[('GSE130078','31732666','CPM'),('GSE149609','32699215','TPM'),('GSE213565','37393256','FPKM')]
rows2=[]
for acc,pmid,unit in series:
    a=extension['rna'][acc]
    lo,hi=a['interval']
    rows2.append(f'''<tr><th scope="row"><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}">{acc}</a><br>
    <a class="note" href="https://pubmed.ncbi.nlm.nih.gov/{pmid}/">Paper</a> · {unit}</th>
    <td>{a['higher']}/{a['pairs']}</td><td>{pretty(a['median'])}</td><td>{pretty(lo)} to {pretty(hi)}</td></tr>''')
(ROOT/'docs/orthogonal.json').write_bytes((ROOT/'output/orthogonal.json').read_bytes())
page=page.replace('@RNA@',''.join(rows2))
page = page.replace("@REPO@", REPO).replace("@FIGURE@", "\n".join(figure)).replace("@TABLE@", "\n".join(table))
result=(f'Probe 31569 gave a median difference of {pretty(first["median"])} ({first["higher"]}/{n} higher). '
        f'The four-probe summary gave {pretty(four["median"])} ({four["lower"]}/{n} lower). '
        f'The two estimates had opposite signs in {switched}/{n} patients ({switched/n:.1%}).')
sign=f"""<div class="splitlabel"><b>{switched} opposite signs</b><b>{n-switched} same sign</b></div>
<div class="splitbar" aria-hidden="true"><i style="flex:{switched}"></i><i style="flex:{n-switched}"></i></div>
<table><thead><tr><th>Probe 31569</th><th>Other four higher</th><th>Other four lower</th></tr></thead>
<tbody><tr><th scope="row">Tumor higher</th><td>{signs['higher_higher']}</td><td><b>{signs['higher_lower']}</b></td></tr>
<tr><th scope="row">Tumor lower</th><td><b>{signs['lower_higher']}</b></td><td>{signs['lower_lower']}</td></tr></tbody></table>
<p class="note">GSE53624 · Each patient contributes once. Higher and lower refer to tumor relative to the same patient’s adjacent tissue.</p>"""
comparison=f"""<table><thead><tr><th>Series</th><th>Pairs</th><th>31569</th><th>Other four</th></tr></thead>
<tbody><tr><th scope="row">GSE53624</th><td>{n}</td><td>{pretty(first['median'])}</td><td>{pretty(four['median'])}</td></tr>
<tr><th scope="row">GSE53622</th><td>{n2}</td><td>{pretty(other['31569']['median'])}</td><td>{pretty(other['other_four']['median'])}</td></tr></tbody></table>
<p class="note">Median within-patient differences in normalized array units. These are separate series from one research program. The second series limits generalization of the reversal.</p>"""
mapping_text=(f'All five probes matched both {tx} in Ensembl 113 when either orientation was allowed. '
              f'Probe 102172 matched as a reverse complement. In an exploratory check excluding it, '
              f'the other three alternatives still gave a negative median ({pretty(three["median"])}, {three["lower"]}/{n} lower in GSE53624).')
for token,value in dict(N=n,RESULT=result,TOTAL=n+n2,SIGN=sign,COMPARE=comparison,MAPPING=mapping_text,
                        SAMPLES=2*n,SAMPLES2=2*n2).items():
    page=page.replace("@"+token+"@",str(value))
import re
assert not re.search(r"@[A-Z0-9]+@",page)
(ROOT / "docs/index.html").write_bytes(page.encode("utf-8"))
