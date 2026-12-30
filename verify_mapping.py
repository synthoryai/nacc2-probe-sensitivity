"""Independently recover NACC2 probes from GPL18109 and Ensembl release 113."""

import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

from reproduce import PROBES, download, require


PLATFORM = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL18nnn/GPL18109/soft/GPL18109_family.soft.gz"
CDNA = "https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz"
TARGET = "ENSG00000148411"


def transcripts(path):
    with gzip.open(path, "rt", encoding="ascii") as source:
        sequence, gene, tx = [], None, None
        for line in source:
            if line.startswith(">"):
                if gene:
                    yield gene, tx, "".join(sequence).upper()
                sequence = []
                tx = line.split()[0][1:]
                match = re.search(r" gene:(ENSG\d+)", line)
                gene = match[1] if match else None
                if gene == TARGET:
                    require("gene_symbol:NACC2 " in line, "Ensembl gene identity changed")
            else:
                sequence.append(line.strip())
        if gene:
            yield gene, tx, "".join(sequence).upper()


def recover(platform, fasta):
    # First select every 60-mer in the target's transcripts, in either orientation.
    words = set()
    for gene, tx, seq in transcripts(fasta):
        if gene == TARGET:
            words.update(seq[i:i+60] for i in range(len(seq)-59))
    complement = str.maketrans("ACGT", "TGCA")
    words |= {w.translate(complement)[::-1] for w in words}
    require(words, "NACC2 missing from cDNA")
    candidates = {}
    with gzip.open(platform, "rt", encoding="utf8", errors="replace") as source:
        next(line for line in source if line.startswith("!platform_table_begin"))
        header = next(source).rstrip().split("\t")
        require(header[:6] == ["ID", "COL", "ROW", "SPOT_ID", "Control Type", "SEQUENCE"],
                "Unexpected platform header")
        for line in source:
            if line.startswith("!"):
                break
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) >= 6 and fields[4] == "FALSE" and fields[5] in words and re.fullmatch("[ACGT]{60}", fields[5]):
                candidates[fields[0]] = fields[5]
    # Exclude probes that also exactly match any other cDNA gene.
    patterns = {key: (s, s.translate(complement)[::-1]) for key, s in candidates.items()}
    ambiguous = set()
    hits = {p: {} for p in candidates}
    for gene, tx, seq in transcripts(fasta):
        if gene == TARGET:
            for key, (forward, reverse) in patterns.items():
                if forward in seq or reverse in seq:
                    hits[key][tx] = "forward" if forward in seq else "reverse complement"
        else:
            for key, (forward, reverse) in patterns.items():
                if forward in seq or reverse in seq:
                    ambiguous.add(key)
    recovered = tuple(sorted(set(candidates) - ambiguous, key=int))
    require(recovered == PROBES, f"Changed set of unique probes: {recovered}")
    matches = {k: dict(sorted(hits[k].items())) for k in recovered}
    for k, mapping in matches.items():
        require(set(mapping) == {"ENST00000371753.5", "ENST00000277554.4"}, "Transcript coverage changed")
        require(set(mapping.values()) == {"reverse complement" if k == "102172" else "forward"},
                "Check probe orientation")
    return recovered, matches


def recover_mapping(out):
    out.mkdir(parents=True, exist_ok=True)
    files = [(PLATFORM, "3f52ea3a8fca8c678748218c41891dfb20ba1aa9d666dbcf1e011e2c93f5d921"),
             (CDNA, "34f848e2dd9c2a4e30d6ff2c7918a3e06c51fe1716c1e955e71e0c36ce28d5ad")]
    paths = []
    for url, fingerprint in files:
        path = out / url.rsplit("/", 1)[1]
        download(url, path)
        with path.open("rb") as handle:
            require(hashlib.file_digest(handle, "sha256").hexdigest() == fingerprint,
                    f"Changed public reference: {path.name}")
        paths.append(path)
    ids, matches = recover(*paths)
    receipt = {"gene": TARGET, "symbol": "NACC2", "ensembl_release": 113,
               "platform": "GPL18109", "unique_probes": list(ids), "transcript_matches": matches, "source_sha256": dict(files)}
    text = json.dumps(receipt, indent=2) + "\n"
    (out / "mapping.json").write_text(text, encoding="utf8")
    return receipt


if __name__ == "__main__":
    print(json.dumps(recover_mapping(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("output")), indent=2))
