"""Compare independent rerun to archived numerical results with tolerances."""
import json,sys
from pathlib import Path
import numpy as np
base=Path(__file__).with_name('results');new=Path(sys.argv[1])
for name,keys in [('string.json',('frequency_Hz','analytic_lattice_Hz','continuum_Hz','scaled_error')),('spin_two.json',('E0_J','E1_M0_J','E0_M1_J','gap_J','S2_excited','triplet_overlap'))]:
    a,b=[json.loads((d/name).read_text()) for d in (base,new)]
    assert len(a)==len(b)
    for r,s in zip(a,b):
        assert r['N']==s['N'] and r.get('mode')==s.get('mode')
        for key in keys: assert np.isclose(r[key],s[key],rtol=2e-7,atol=2e-7),(name,key,r[key],s[key])
print('Independent rerun matches baseline within declared tolerances.')
