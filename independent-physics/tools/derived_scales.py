from decimal import Decimal as D,localcontext
from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
vals={r['constant_id']:r for r in csv.DictReader((R/'registry/constants.csv').open())}
with localcontext() as c:
    c.prec=60
    gf=D(vals['K.007']['value']);u=D(vals['K.007']['standard_uncertainty'])
    v=(D(2).sqrt()*gf).sqrt()**-1
    uv=v*u/(2*gf)
    # First-order propagation of the quoted standard uncertainty; not a bound or loop matching.
    result=dict(v_tree_central_GeV=str(v),v_tree_linear_standard_uncertainty_GeV=str(uv),scope='conditional tree-level central-value calculation; numerical digits not experimental precision')
(R/'evidence/derived_scales.json').write_text(json.dumps(result,indent=2)+'\n')
