"""Independent signed-basis comparison and exact certificate replay."""
import csv, tempfile, unittest
from fractions import Fraction as Q
from pathlib import Path
import sys
import numpy as np
import slr613
sys.path.insert(0,str(slr613.HERE.parent))

class Certificate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.model=slr613.matrices(4)

    def test_model(self):
        from tft_solver import build
        X,P,S,V,o,states,sign=self.model
        H,source_states=build(4,9,8)
        order={s:i for i,s in enumerate(source_states)}
        index=[order[s] for s in states]
        D=np.sqrt(o); source=H[index,:][:,index].multiply(sign[:,None]).multiply(sign[None,:])
        reconstructed=(X+9*P).astype(float).multiply(D[None,:]).multiply(1/D[:,None])/4
        err=(source-reconstructed).tocoo()
        self.assertLess(max(abs(err.data),default=0),1e-12)

    def test_archived(self):
        rows=slr613.archived()
        self.assertEqual(len(rows),4)
        self.assertTrue(all(r["delta_conditional"]>0 for r in rows))

    def test_witnesses(self):
        for rho in (9,64):
            with np.load(slr613.HERE/"results"/f"witness_rho{rho}.npz",allow_pickle=False) as data:
                row,_=slr613.solve(4,rho,self.model,{k:data[k] for k in data.files})
            with (slr613.HERE/"results"/"certified_N4.csv").open() as h:
                old=next(r for r in csv.DictReader(h) if int(r["rho"])==rho)
            for name in ["ground_E_lower","ground_E_upper","tree_gap_lower","ground_vector_error_upper","Fv_lower","Fv_upper","Fs_lower","Fs_upper","delta_lower","delta_upper","p_difference_lower"]:
                self.assertEqual(Q(row[name]),Q(old[name]))
            self.assertGreater(Q(row["delta_lower"]),Q(0))
            self.assertGreater(Q(row["p_difference_lower"]),Q(0))
            archive=next(r for r in slr613.archived() if r["N"]==4 and r["rho"]==rho)
            self.assertLess(float(Q(row["delta_lower"])),archive["delta_conditional"])
            self.assertGreater(float(Q(row["delta_upper"])),archive["delta_conditional"])

    def test_quadratic_identity(self):
        for E in map(Q,range(10)):
            z=Q(5,6);f=Q(11,7);y=Q(3,11);b=E*E+z*z
            q=2*E*f*y-E*b*y*y
            r=f-b*y; exact=E*f*f/b
            self.assertEqual(exact-q,E*r*r/b)
            self.assertLessEqual(exact-q,r*r/(2*z))
            self.assertGreaterEqual(exact-q,0)

if __name__=="__main__":unittest.main()
