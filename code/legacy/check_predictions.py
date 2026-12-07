"""Separate finite checks with the Gamma-zeta formula and exact polynomial controls."""
import hashlib,json
from fractions import Fraction as Q
from pathlib import Path
import mpmath as mp
import sympy as sp

root=Path(__file__).resolve().parents[1]
out=root/'results'
cert=json.loads((out/'certificate.json').read_text()); data=(out/'predictions.json').read_bytes()
assert hashlib.sha256(data).hexdigest()==cert['prediction_sha256']
mp.mp.dps=60
def number(v):
    q=Q(v);return mp.mpf(q.numerator)/q.denominator
def xi(s):
    return s*(s-1)*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)/2
checks=[]
for r in json.loads(data):
    for sign in (-1,1):
        s=mp.mpc(mp.mpf('.5')+sign*number(r['test_offset']),r['height'])
        value=-mp.re(xi(s))
        assert value>=number(r['promised_floor'])
        checks.append({'t':r['height'],'side':sign,'observed_signed_real':mp.nstr(value,26)})
# Positive real signal on an open line interval coexists with off-line zeros.
u=sp.symbols('u')
d=sp.Rational(1,8)
p=u*(1-u)*((u-sp.Rational(1,2))**2+d**2)
assert all(sp.simplify(p.subs(u,z))==0 for z in (0,1,sp.Rational(1,2)+sp.I*d,sp.Rational(1,2)-sp.I*d))
# Both endpoints of X=t(t-1) are zeros, and X' vanishes between them.
assert sp.diff(u*(u-1),u).subs(u,sp.Rational(1,2))==0
# The middle-third rule continues even when the first probe is an exact zero.
from verify_gap import shrink, minimal_panels

class ExactLine:
    def get(self, kind, t):
        assert kind == 'real'
        value = Q(1, 3) - t
        return value, value

trial = shrink(ExactLine(), Q(0), Q(1), Q(1, 4), 1)
assert trial['history'][0][:2] == [Q(0), Q(2, 3)]
assert trial['low'] < Q(1, 3) < trial['high']
# At an equality threshold, the previous even Simpson count must be rejected.
C=Q(2,180)*2**4*24*100000*8**4
assert minimal_panels(Q(1,10**14)+C/100**4)==102
(out/'separate_checks.json').write_text(json.dumps({'positive_probes':checks,'axis_only_false_claim':'REJECTED',
    'zero_derivative_between_line_zeros':'CONFIRMED','exact_zero_probe_fallback':'PASS',
    'strict_budget_equality':'PASS','scope':'60-digit diagnostic; main certificate uses directed intervals'},indent=2)+'\n')
print('PASS: 12 signed off-axis evaluations via Gamma-zeta and four targeted controls.')
