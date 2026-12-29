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

    def test_orthogonal_receipt(self):
        extra=json.loads(Path('docs/orthogonal.json').read_text())
        for series,n in [('GSE53624',119),('GSE53622',60)]:
            self.assertEqual(extra['labels'][series],dict(cancer_Cy3=0,cancer_Cy5=n,normal_Cy3=n,normal_Cy5=0))
        for accession,tot,higher,median in [('GSE130078',23,20,.676214),('GSE149609',10,6,.135993),('GSE213565',10,5,-.095862)]:
            r=extra['rna'][accession]
            self.assertEqual((r['pairs'],r['higher'],r['median']),(tot,higher,median))
            self.assertEqual(r['pairs'],sum(r[k] for k in ('lower','higher','ties')))
            self.assertIn(f"{higher}/{tot}", self.page)
            for number in [median,*r['interval']]:
                self.assertIn(f"{number:+.3f}".replace("-","−"),self.page)
            self.assertEqual(r['margin_verdict'],'weakened' if tot==23 else 'inconclusive')
        self.assertIn('Cy5 to every tumor',self.page)
        self.assertIn('probe-specific dye effect',self.page)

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
