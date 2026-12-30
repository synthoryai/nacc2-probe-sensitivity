import csv
import unittest
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory

import build_page
import orthogonal
import receipt
import reproduce


class InputChecks(unittest.TestCase):
    def test_swapped_rna(self):
        rows = orthogonal.roster()
        for field in ("sample", "title", "tissue", "url"):
            with self.subTest(field=field), self.assertRaises(ValueError):
                changed = deepcopy(rows)
                changed[0][field] = changed[1][field]
                orthogonal.validate_labels(changed)

    def test_cached_size(self):
        with TemporaryDirectory() as d:
            path = Path(d) / "example.gz"
            path.write_bytes(b"truncated")
            with self.assertRaisesRegex(ValueError, "size"):
                reproduce.download(reproduce.URL, path)

    def test_dye_and_rna(self):
        public = receipt.load(build_page.DOC / "evidence.json")
        for section in ("labels", "rna"):
            extra = receipt.load(build_page.DOC / "orthogonal.json")
            extra[section].pop(next(iter(extra[section])))
            with self.assertRaisesRegex(ValueError, "Field set"):
                build_page.verify(public["analysis"], public["mapping"], extra)

    def test_csv(self):
        with (build_page.DOC / "estimates.csv").open(encoding="utf8") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 17)
        arrays = receipt.load(build_page.DOC / "evidence.json")["analysis"]
        rna = receipt.load(build_page.DOC / "orthogonal.json")["rna"]
        for row in rows:
            series = row["series"]
            expected = (arrays[series]["comparisons"][row["measure"]] if series in arrays
                        else rna[series])
            for key in ("higher", "lower", "median"):
                self.assertEqual(float(row[key]), expected[key])

    def test_figure_identities(self):
        from xml.etree import ElementTree
        data = receipt.load(build_page.DOC / "evidence.json")["analysis"]
        for study, values in data.items():
            chart = build_page.plot(study, values["comparisons"])
            self.assertIn(f'id="{study}"', chart)
            self.assertIn("Only 31569" if study == "GSE53624" else "All five medians", chart)
            svg = ElementTree.fromstring(chart[chart.index("<svg"):chart.index("</svg>") + 6])
            bars = svg.findall("{*}rect")
            self.assertEqual(len(bars), 6)
            for bar in bars:
                self.assertGreater(float(bar.attrib["x"]), 170)
                self.assertLess(float(bar.attrib["x"]) + float(bar.attrib["width"]), 720)

    def test_mapping_roundtrip(self):
        import hashlib
        import json
        from unittest.mock import patch
        import verify_mapping

        expected = receipt.load(build_page.DOC / "evidence.json")["mapping"]
        found = (tuple(expected["unique_probes"]), expected["transcript_matches"])
        with TemporaryDirectory() as d:
            out = Path(d)
            digests = []
            for url in (verify_mapping.PLATFORM, verify_mapping.CDNA):
                (out / url.split("/")[-1]).touch()
                digests.append(expected["source_sha256"][url])
            with patch.object(verify_mapping, "download"), patch.object(
                verify_mapping, "recover", return_value=found
            ), patch.object(hashlib, "file_digest") as fingerprint:
                fingerprint.return_value.hexdigest.side_effect = digests
                actual = verify_mapping.recover_mapping(out)
            receipt.compare(actual, expected)
            self.assertEqual(actual, json.loads((out / "mapping.json").read_text()))
