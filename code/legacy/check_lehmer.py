"""Compare both proven local brackets with separately indexed FLINT zero enclosures."""
from fractions import Fraction as Q
from pathlib import Path
import json
from flint import acb, ctx
from lehmer_pair import ball
from xi_oracle import Oracle

root=Path(__file__).resolve().parents[1]
record=json.loads((root/'results'/'lehmer_certificate.json').read_text())
ctx.prec=160
comparisons=[]
for n,box in zip((6709,6710),record['boxes']):
    z=acb.zeta_zero(n)
    lo=ball(Q(box['root']['low']))
    hi=ball(Q(box['root']['high']))
    assert z.real==ball(Q(1,2)) and lo<z.imag and z.imag<hi
    comparisons.append(dict(index=n,ordinate=str(z.imag),inside_bracket=True))
# Exercise the low-height evaluator's guard without constructing unused quadrature nodes.
try:
    dummy=object.__new__(Oracle)
    dummy.evaluations=0
    dummy.get('real',7005)
except ValueError:
    pass
else:
    raise AssertionError('Low-height guard failed')
(root/'results'/'lehmer_crosscheck.json').write_text(json.dumps(
    dict(indexed_checks=comparisons,low_height_backend_refuses_7005=True,
         shared_library='Both high-height computations use FLINT'),indent=2)+'\n')
print(comparisons)
