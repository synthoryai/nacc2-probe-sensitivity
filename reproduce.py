"""Recompute the GSE53624 NACC2 probe comparison from the public GEO matrix."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import shutil
from collections import defaultdict
from pathlib import Path
from statistics import median
from urllib.request import Request, urlopen


URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53624/matrix/GSE53624_series_matrix.txt.gz"
SHA256 = "15e9a81f33cddd902cf19e0c55836102310a5871ddb762d8c583c905ec885896"
PROBES = ("31569", "62267", "68709", "102172", "131532")
ROOT = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def download(url, path):
    if path.exists():
        return
    temporary = path.with_suffix(".part")
    try:
        request = Request(url, headers={"User-Agent": "Synthory-NACC2-reproduction/1.0"})
        with urlopen(request, timeout=180) as response, temporary.open("wb") as output:
            shutil.copyfileobj(response, output)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


SERIES = {
    "GSE53624": (URL, SHA256, 119),
    "GSE53622": (URL.replace("53624","53622"),
                 "e8039e95682e5fd3847ac6e0952cb143574ea385809205a10416f46914e9f828", 60),
}


def extract(path, series="GSE53624"):
    _, digest, n = SERIES[series]
    with path.open("rb") as handle:
        require(hashlib.file_digest(handle, "sha256").hexdigest() == digest,
                "Public matrix differs from the pinned GEO release")
    fields = {}
    values = {}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        lines = (row for row in csv.reader(handle, delimiter="\t") if row)
        for key, *columns in lines:
            if key == "!series_matrix_table_begin":
                break
            if key in {"!Sample_title", "!Sample_geo_accession", "!Sample_platform_id"}:
                fields[key] = columns
            if key == "!Sample_characteristics_ch1" and columns and columns[0].startswith("patient id: "):
                fields["patients"] = columns
        accession = fields["!Sample_geo_accession"]
        require(next(lines) == ["ID_REF", *accession], "GEO columns differ from their metadata")
        require(len(accession) == len(set(accession)) == 2*n, "Unexpected sample count")
        require(set(fields["!Sample_platform_id"]) == {"GPL18109"}, "Unexpected platform")
        for key, *columns in lines:
            if key == "!series_matrix_table_end":
                break
            if key in PROBES:
                require(key not in values and len(columns) == len(accession), "Invalid probe row")
                values[key] = [float(value) for value in columns]
                require(all(math.isfinite(value) for value in values[key]), f"Nonfinite value in {key}")
    require(set(values) == set(PROBES), "Missing prespecified probe IDs")

    pairs = defaultdict(dict)
    for i, (title, donor) in enumerate(zip(fields["!Sample_title"], fields["patients"], strict=True)):
        match = re.fullmatch(r"(cancer|normal) tissue from patient (\d+)", title)
        require(match is not None and donor == f"patient id: ec{match[2]}", "Patient ID and title disagree")
        require(match[1] not in pairs[donor], "Duplicate tissue per donor")
        pairs[donor][match[1]] = i
    require(len(pairs) == n and all(set(pair) == {"cancer", "normal"} for pair in pairs.values()),
            "Invalid donor pairs")

    paired = []
    for donor, pair in sorted(pairs.items()):
        tumor, normal = pair["cancer"], pair["normal"]
        differences = {probe: values[probe][tumor] - values[probe][normal] for probe in PROBES}
        paired.append({
            "same_orientation": median(differences[p] for p in PROBES[1:] if p != "102172"),
            "tumor_gsm": accession[tumor], "normal_gsm": accession[normal],
            **differences, "other_four": median(differences[probe] for probe in PROBES[1:]),
        })
    return paired


def summarise(paired, series="GSE53624"):
    rows = {}
    for key in (*PROBES, "other_four", "same_orientation"):
        effects = [pair[key] for pair in paired]
        rows[key] = {
            "n": len(effects), "median": median(effects),
            "higher": sum(delta > 0 for delta in effects),
            "lower": sum(delta < 0 for delta in effects),
        }
    first, other = rows[PROBES[0]], rows["other_four"]
    reversal = (
        first["median"] >= 0.5 and other["median"] <= -0.5
        and first["higher"] / first["n"] >= 0.7 and other["lower"] / other["n"] >= 0.7
    )
    cross = {"higher_lower":0,"lower_higher":0,"higher_higher":0,"lower_lower":0}
    for pair in paired:
        a, b = pair[PROBES[0]], pair["other_four"]
        require(a != 0 and b != 0, "A tie requires separate reporting")
        cross[("higher" if a > 0 else "lower")+"_"+("higher" if b > 0 else "lower")] += 1
    return {"series": series, "platform":"GPL18109", "source": SERIES[series][0],
            "matrix_sha256": SERIES[series][1], "comparisons": rows, "paired_signs":cross,
            "descriptive_reversal_criterion_met":reversal}


def check(result):
    expected = json.loads((ROOT/"expected.json").read_text(encoding="utf8"))
    require(set(result)==set(expected)==set(SERIES), "Series missing")
    for series, ref in expected.items():
        actual = result[series]
        require(actual["series"]==series and actual["matrix_sha256"]==SERIES[series][1],"Series identity")
        for field in ["paired_signs","descriptive_reversal_criterion_met"]:
            require(actual[field]==ref[field],f"{series}: {field}")
        require(set(actual["comparisons"])==set(ref["comparisons"])==set(PROBES)|{"other_four","same_orientation"}, "Probe summary missing")
        for key, row in ref["comparisons"].items():
            obs=actual["comparisons"][key]
            for field in ("n","higher","lower"):
                require(obs[field]==row[field],f"{series} {key} changed {field}")
            require(math.isclose(obs["median"],row["median"],rel_tol=0,abs_tol=1e-10),f"{series} {key} median")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=Path("output"))
    parser.add_argument("--matrix",type=Path,help="Local GSE53624 matrix")
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    results={}
    for series,(url,digest,n) in SERIES.items():
        path=args.matrix if series=="GSE53624" and args.matrix else args.output/url.rsplit("/",1)[1]
        if not path.exists(): download(url,path)
        paired=extract(path,series)
        results[series]=summarise(paired,series)
        print(series, len(paired), "pairs verified")
        with (args.output/(series+"-paired-probe-differences.csv")).open("w",newline="",encoding="utf8") as file:
            writer=csv.DictWriter(file,fieldnames=list(paired[0]))
            writer.writeheader()
            writer.writerows(paired)
    check(results)
    (args.output/"results.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf8")
    print("Two series, individual probes, sensitivity summaries and sign tables agree.")


if __name__=="__main__":
    main()
