"""Generate the public research page from a verified aggregate receipt."""

import json
from pathlib import Path
from reproduce import check, PROBES

ROOT = Path(__file__).resolve().parent
REPO = "https://github.com/synthoryai/nacc2-probe-sensitivity"
data = json.loads((ROOT / "output/results.json").read_text(encoding="utf8"))
check(data)
rows = data["comparisons"]
labels = [*PROBES, "other_four"]
names = {key: key if key != "other_four" else "Other four" for key in labels}
figure, table = [], []
for tick in range(-4, 4):
    x = 420 + tick * 70
    color = "#67796d" if tick == 0 else "#e4e5dc"
    figure.append(f'<path d="M{x} 18v283" stroke="{color}"/><text x="{x}" y="326" text-anchor="middle">{tick/4:g}</text>')
for n, key in enumerate(labels):
    val = rows[key]
    value = val["median"]
    y = 39 + n * 43 + (27 if n == 5 else 0)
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
<meta name="description" content="A reproducible analysis of all 119 tumor–normal pairs in GSE53624. See how the direction of the NACC2 contrast depends on the selected array probes.">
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
</style>
</head>
<body>
<header><b>Synthory</b><a href="@REPO@">View on GitHub ↗</a></header>
<main>
<div class="kicker">Esophageal cancer · GSE53624 · 119 paired samples</div>
<h1>Probe choice reverses the NACC2 tumor–normal contrast</h1>
<div class="tags" aria-label="Topics"><span>Cancer biology</span><span>Method improvement</span><span>Reproducibility</span><span>Practical research use</span></div>
<section class="abstract">
<h2>Abstract</h2>
<p><strong>Background</strong>Microarray probes assigned to the same gene may yield different estimates of tumor-associated RNA expression.</p>
<p><strong>Methods</strong>We analyzed tumor and adjacent normal tissue from 119 patients with esophageal squamous cell carcinoma. We identified five probes that matched NACC2 in Ensembl release 113. For each patient, we compared the tumor-minus-normal difference for the first probe in numeric order with the median difference for the other four.</p>
<p><strong>Results</strong>Probe 31569 gave a median difference of +0.519, with higher tumor values in 89 of 119 pairs. The four-probe summary gave −0.811, with lower tumor values in 97 of 119 pairs. All four alternative probes also had negative medians individually.</p>
<p><strong>Conclusions</strong>Probe selection reversed the estimated direction in this cohort. Determining whether different transcripts explain the discrepancy requires an independent assay.</p>
</section>
<h2>One gene, opposing directions</h2>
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
<h2>Practical research use</h2>
<p>When a gene has several plausible probes, report their individual contrasts before interpreting a single gene-level direction. This example shows how a choice of probe can change the interpretation for the same patients.</p>
<p>The descriptive reversal rule required opposite median signs, an absolute median of at least 0.50 for both summaries and at least 70% of pairs agreeing with each direction. Both summaries met the rule. These comparisons cannot identify which probe best represents total NACC2 RNA.</p>
<h2>Reproduce the analysis</h2>
<p><a href="@REPO@/actions/workflows/reproduce.yml">Check the GitHub Actions run</a> or <a href="@REPO@/archive/refs/heads/main.zip">download the code</a>. From the extracted directory, run the following with Python 3.12 or later.</p>
<pre><code>python verify_mapping.py
python reproduce.py
python build_page.py</code></pre>
<p>The scripts verify the public inputs by checksum, recover the five probes, match tissue pairs by patient identifier and rebuild the table and plot. They use the deposited normalized values without further transformation. This reproduces the analysis of the original cohort. Independent biological replication and reconstruction of the original array normalization are outside its scope.</p>
<h2>Data and references</h2>
<ul>
<li><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53624">GSE53624</a> · 238 paired-tissue profiles</li>
<li><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL18109">GPL18109</a> · Array probe sequences</li>
<li><a href="https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/cdna/">Ensembl release 113</a> · Human cDNA reference</li>
<li><a href="https://pubmed.ncbi.nlm.nih.gov/24522499/">Li et al. Gut. 2014.</a> · Original cohort publication</li>
</ul>
</main>
<footer><span>Synthory Research</span><a href="@REPO@/blob/main/reproduce.py">Analysis code ↗</a></footer>
</body></html>
"""
page = page.replace("@REPO@", REPO).replace("@FIGURE@", "\n".join(figure)).replace("@TABLE@", "\n".join(table))
(ROOT / "docs/index.html").write_bytes(page.encode("utf-8"))
