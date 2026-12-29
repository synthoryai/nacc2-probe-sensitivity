import copy
import json
import unittest
from pathlib import Path
from reproduce import check

class PublicationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(Path('docs/evidence.json').read_text(encoding="utf8"))['analysis']
        cls.page = Path('docs/index.html').read_text(encoding="utf8")

    def test_opposite_signs(self):
        check(self.data)
        for series, record in self.data.items():
            c = record['paired_signs']
            p = record['comparisons']
            self.assertEqual(sum(c.values()),p['31569']['n'])
            self.assertEqual(c['higher_lower']+c['higher_higher'],p['31569']['higher'])
            self.assertEqual(c['lower_higher']+c['higher_higher'],p['other_four']['higher'])
            self.assertIn(series,self.page)
        self.assertIn("73/119",self.page)
        self.assertIn("179 pairs",self.page)
        self.assertIn("61.3%",self.page)
        self.assertIn("238 tissue profiles",self.page)
        self.assertIn("46 same sign",self.page)
        self.assertIn("95/119",self.page)
        self.assertNotIn("GSM",self.page)

    def test_mismatch_fails(self):
        for key in ['GSE53624','GSE53622']:
            data=copy.deepcopy(self.data)
            data[key]['paired_signs']['higher_lower'] += 1
            with self.assertRaises(ValueError):
                check(data)
            data=copy.deepcopy(self.data)
            data[key]['comparisons']['same_orientation']['median'] += 0.01
            with self.assertRaises(ValueError):
                check(data)
