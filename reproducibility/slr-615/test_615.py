import unittest
from fractions import Fraction as Q
from pathlib import Path
import csv,json
from slr615 import patch,translation_obstruction,obstruction,finite_intervals,finite_witness_check,TRIAL_ENERGY,TERMS
class Test615(unittest.TestCase):
    def test_local_obstruction(self):
        got=obstruction()
        archived=json.loads((Path(__file__).parent/'results/patch_obstruction.json').read_text())
        self.assertEqual(got,archived)
        self.assertLess(Q(got["C_exact"]),0)
        self.assertTrue(-12<=Q(got["E_exact"])<TRIAL_ENERGY)
        self.assertEqual(len(TERMS),11)
    def test_translation_consistent_relaxation(self):
        got=translation_obstruction(*patch())
        self.assertEqual(got,json.loads((Path(__file__).parent/"results/translation_obstruction.json").read_text()))
        self.assertEqual(Q(got["C_exact"]),0)
        self.assertTrue(-12<=Q(got["E_exact"])<TRIAL_ENERGY)
    def test_finite_positivity_witness(self):
        for n in [4,8,10,12,14,16,18,20,22]:
            self.assertGreater(finite_witness_check(n)["gamma"],0)
    def test_exact_periodic_intervals(self):
        rows=finite_intervals()
        with (Path(__file__).parent/'results/finite_scalar_intervals.csv').open() as f:
            archived=list(csv.DictReader(f))
        for a,b in zip(rows,archived):
            self.assertEqual(a["lower_exact"],b["lower_exact"])
            self.assertEqual(a["upper_exact"],b["upper_exact"])
            self.assertGreater(Q(a["lower_exact"]),0)
if __name__=='__main__':unittest.main()
