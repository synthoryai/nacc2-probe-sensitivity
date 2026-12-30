"""Render released or freshly verified results with separate destinations."""

import csv
import json
from pathlib import Path

import receipt
from reproduce import check, PROBES

ROOT = Path(__file__).resolve().parent
DOC = ROOT / "docs"
REPO = "https://github.com/synthoryai/nacc2-probe-sensitivity"


def payload(data, mapping):
    return dict(analysis=data, mapping=mapping, absolute_median_tolerance=1e-10,
                count_tolerance=0, starting_point="Deposited normalized GEO matrices")


def verify(data, mapping, extension):
    check(data)
    reference = receipt.load(DOC / "evidence.json")
    count = receipt.compare(payload(data, mapping), reference, atol=1e-10)
    return count + receipt.compare(extension, receipt.load(DOC / "orthogonal.json"))


def plot(series_id, comparisons):
    figure, table = [], []
    for tick in range(-5, 4):
        x = 547 + tick * 70
        color = "#67796d" if tick == 0 else "#e4e5dc"
        figure.append(f'<path d="M{x} 18v283" stroke="{color}"/><text x="{x}" y="326" text-anchor="middle">{tick/4:g}</text>')
    for row_index, key in enumerate(labels):
        val = comparisons[key]
        value = val["median"]
        y = 39 + row_index * 43 + (27 if row_index == 5 else 0)
        col = "#286854" if value > 0 else "#a84c2b"
        end = 547 + value * 280
        anchor = "start" if value > 0 else "end"
        v = f"{value:+.3f}".replace("-", "−")
        figure.append(f'<text x="6" y="{y+5}">{names[key]}</text><rect x="{min(end,547):.2f}" y="{y-10}" width="{abs(value)*280:.2f}" height="20" rx="2" fill="{col}"/><text x="{end + (8 if value>0 else -8):.2f}" y="{y+5}" text-anchor="{anchor}" fill="{col}" font-weight="bold">{v}</text>')
        table.append(f'<tr><th scope="row">{names[key]}</th><td>{v}</td><td>{val["higher"]}</td><td>{val["lower"]}</td></tr>')
    panel = """<section class="panel" id="@KEY@"><h3>@KEY@ · @PAIRS@ pairs</h3><figure>
<svg viewBox="0 0 800 350" role="img" aria-labelledby="ft@KEY@ fd@KEY@" xmlns="http://www.w3.org/2000/svg">
<title id="ft@KEY@">Median tumor-minus-normal differences for five probes and the four-probe summary</title>
<desc id="fd@KEY@">@DIRECTION@ The table gives all estimates and counts.</desc>
<path d="M6 239H794" stroke="#c2c8bc" stroke-dasharray="3 4"/>
@FIGURE@
</svg>
<figcaption>Median paired difference in normalized array units. Positive values indicate higher signal in tumor tissue. The last row summarizes the other four probes within each patient before taking the cohort median.</figcaption>
</figure>
<table aria-label="Median differences and number of pairs with higher or lower tumor values">
<thead><tr><th scope="col">Probe</th><th scope="col">Median</th><th scope="col">Higher</th><th scope="col">Lower</th></tr></thead>
<tbody>@TABLE@</tbody></table></section>"""
    direction = ("Only 31569 had a positive median." if series_id == "GSE53624"
                 else "All five medians were negative.")
    return (panel.replace("@KEY@", series_id).replace("@DIRECTION@", direction)
            .replace("@PAIRS@", str(comparisons["31569"]["n"]))
            .replace("@FIGURE@", "\n".join(figure)).replace("@TABLE@", "\n".join(table)))


labels = [*PROBES, "other_four"]
names = {key: key if key != "other_four" else "Other four" for key in labels}


def render(output, data, mapping, extension):
    verify(data, mapping, extension)
    if output != DOC:
        (output / "evidence.json").write_bytes((json.dumps(payload(data, mapping), indent=2,
                                                      sort_keys=True, allow_nan=False) + "\n").encode())
        (output / "verification.json").write_bytes((DOC / "verification.json").read_bytes())
    with (output / "estimates.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["series", "measure", "units", "pairs", "higher", "lower",
                         "median", "simultaneous_low", "simultaneous_high"])
        for acc in ("GSE53624", "GSE53622"):
            for k in [*labels, "same_orientation"]:
                row = data[acc]["comparisons"][k]
                writer.writerow([acc, k, "normalized array", row["n"], row["higher"],
                                 row["lower"], row["median"], "", ""])
        for acc, unit in [("GSE130078", "CPM"), ("GSE149609", "TPM"), ("GSE213565", "FPKM")]:
            row = extension["rna"][acc]
            writer.writerow([acc, "NACC2", f"log2({unit} + 1)", row["pairs"], row["higher"],
                             row["lower"], row["median"], *row["interval"]])
    index, related = data["GSE53624"], data["GSE53622"]
    rows, other = index["comparisons"], related["comparisons"]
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
    second = sum(related["paired_signs"][k] for k in ("higher_lower", "lower_higher"))
    plots = plot("GSE53624", rows) + plot("GSE53622", other)
    page = (ROOT / "article.html").read_text(encoding="utf8")
    series=[('GSE130078','31732666','CPM'),('GSE149609','32699215','TPM'),('GSE213565','37393256','FPKM')]
    rows2=[]
    for acc,pmid,unit in series:
        a=extension['rna'][acc]
        lo,hi=a['interval']
        rows2.append(f'''<tr><th scope="row"><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}">{acc}</a><br>
        <a class="note" href="https://pubmed.ncbi.nlm.nih.gov/{pmid}/">Paper</a> · {unit}</th>
        <td>{a['higher']}/{a['pairs']}</td><td>{pretty(a['median'])}</td><td>{pretty(lo)} to {pretty(hi)}</td></tr>''')

    page=page.replace('@RNA@',''.join(rows2))
    page = page.replace("@REPO@", REPO).replace("@PLOTS@", plots)
    result=(f'Probe 31569 gave a median difference of {pretty(first["median"])} ({first["higher"]}/{n} higher). '
            f'The four-probe summary gave {pretty(four["median"])} ({four["lower"]}/{n} lower). '
            f'The two estimates had opposite signs in {switched}/{n} patients ({switched/n:.1%}).')
    sign=f"""<div class="splitlabel"><b>{switched} opposite signs</b><b>{n-switched} same sign</b></div>
    <div class="splitbar" aria-hidden="true"><i style="flex:{switched}"></i><i style="flex:{n-switched}"></i></div>
    <table><thead><tr><th>Probe 31569</th><th>Other four higher</th><th>Other four lower</th></tr></thead>
    <tbody><tr><th scope="row">Tumor higher</th><td>{signs['higher_higher']}</td><td><b>{signs['higher_lower']}</b></td></tr>
    <tr><th scope="row">Tumor lower</th><td><b>{signs['lower_higher']}</b></td><td>{signs['lower_lower']}</td></tr></tbody></table>
    <p class="note">GSE53624 · Each patient contributes once. Higher and lower refer to tumor relative to the same patient’s adjacent tissue.</p>"""
    comparison=f"""<table><thead><tr><th>Series</th><th>Pairs</th><th>31569</th><th>Other four</th><th>Opposite signs</th></tr></thead>
    <tbody><tr><th scope="row">GSE53624</th><td>{n}</td><td>{pretty(first['median'])}</td><td>{pretty(four['median'])}</td><td>{switched}/{n}</td></tr>
    <tr><th scope="row">GSE53622</th><td>{n2}</td><td>{pretty(other['31569']['median'])}</td><td>{pretty(other['other_four']['median'])}</td><td>{second}/{n2}</td></tr></tbody></table>
    <p class="note">Median within-patient differences in normalized array units. These are separate series from one research program. The second series limits generalization of the reversal.</p>"""
    mapping_text=(f'All five probes matched both {tx} in Ensembl 113 when either orientation was allowed. '
                  f'Probe 102172 matched as a reverse complement. In an exploratory check excluding it, '
                  f'the other three alternatives still gave a negative median ({pretty(three["median"])}, {three["lower"]}/{n} lower in GSE53624).')
    for token,value in dict(N=n,N2=n2,OPPOSITE=switched,OTHER=second,RESULT=result,TOTAL=n+n2,SIGN=sign,COMPARE=comparison,MAPPING=mapping_text,
                            SAMPLES=2*n,SAMPLES2=2*n2).items():
        page=page.replace("@"+token+"@",str(value))
    import re
    assert not re.search(r"@[A-Z0-9]+@",page)
    (output / "index.html").write_bytes(page.encode("utf-8"))


if __name__ == "__main__":
    reference = receipt.load(DOC / "evidence.json")
    render(DOC, reference["analysis"], reference["mapping"], receipt.load(DOC / "orthogonal.json"))
