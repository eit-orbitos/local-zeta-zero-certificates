"""Apply T6 and T7 to the historical Lehmer pair using a normalized xi Taylor expansion."""
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import json
from flint import arb, acb, acb_series, ctx
from verify_gap import boundary, shrink, cover_gap

OUT = Path(__file__).resolve().parents[1]/'results'/'lehmer_certificate.json'
T = 7005 + Q(21,256)
R, r = Q(1,4), Q(1,32)
D = 20
B = 200000
CAP, WIDTH = Q(1,128), Q(1,1024)
BOXES = [(7005+Q(62,1000),7005+Q(64,1000),1),
         (7005+Q(99,1000),7005+Q(102,1000),-1)]


def ball(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def exact(x):
    mantissa, exponent = x.man_exp()
    return Q(int(mantissa))*Q(2)**int(exponent)


def endpoints(x):
    if not x.is_finite():
        raise ArithmeticError('Nonfinite ball')
    return exact(x.lower()),exact(x.upper())


def tail(k):
    falling = prod(range(D+2-k,D+2))
    return 2*B*falling/R**k*(r/R)**(D+1-k)


class LocalXi:
    def __init__(self):
        i = acb(0,1)
        s0 = acb(arb(1)/2,ball(T))
        log_pi = arb.pi().log()
        log_scale = (s0/2).lgamma().real - s0.real*log_pi/2 + abs(s0*(s0-1)/2).log()
        outer = acb(arb(arb(1)/2,ball(R)),arb(ball(T),ball(R)))
        pref = abs(outer*(outer-1)/2)*((outer/2).lgamma().real-outer.real*log_pi/2-log_scale).exp()
        # Partial summation on Re(s)>0 gives |zeta| <= |s/(s-1)| + |s|/Re(s).
        zbound = abs(outer/(outer-1))+abs(outer)/outer.real.lower()
        assert pref*zbound < B
        self.outer_bounds = [endpoints(b)[1] for b in (pref,zbound)]
        s = acb_series([s0,i],D+1)
        series = s*(s-1)/2*((s/2).lgamma()-s*log_pi/2-log_scale).exp()*s.zeta()
        assert all(series[j].imag.contains(0) for j in range(D+1))
        self.coef = [series[j].real for j in range(D+1)]
        upper = sum(j*(j-1)*abs(self.coef[j])*ball(r)**(j-2) for j in range(2,D+1)) + ball(tail(2))
        assert upper < 32
        self.curvature = endpoints(upper)[1]

    def get(self,kind,t,x=0):
        z = acb(ball(t-T),-ball(x))
        assert abs(z) < ball(r)
        k = {'real':0,'derivative':1}[kind]
        value = acb(0)
        for j in range(D,k-1,-1):
            value = value*z+(j if k else 1)*self.coef[j]
        lo,hi = endpoints(-value.real if k else value.real)
        return lo-tail(k),hi+tail(k)


def main():
    ctx.prec=160
    ctx.cap=D+1
    oracle=LocalXi()
    # On all points of the cap, including horizontal Taylor segments.
    assert max(abs(t-T) for a,b,_ in BOXES for t in (a,b))+CAP < r
    M=Q(32)
    boxes=[]
    for a,b,eps in BOXES:
        wall=boundary(oracle,a,b,WIDTH,eps,M)
        root=shrink(oracle,a,b,WIDTH,eps)
        boxes.append({'boundary':wall,'root':root})
    cells=cover_gap(oracle,BOXES[0][1],BOXES[1][0],M,CAP)
    assert all(c['radius']>=WIDTH for c in cells)
    report=dict(status='PASS',center=T,outer_radius=R,inner_radius=r,
                upper_prefactor_and_zeta=oracle.outer_bounds,outer_bound=B,
                degree=D,precision_bits=ctx.prec,curvature_upper=oracle.curvature,
                curvature_used=M,tail_bounds=[tail(k) for k in (0,1,2)],
                taylor_coefficient_intervals=[endpoints(a) for a in oracle.coef],
                boxes=boxes,axis_cover=cells,uniform_half_width=WIDTH)
    OUT.write_text(json.dumps(report,indent=2,default=str)+'\n')
    print('PASS',len(cells),float(oracle.curvature),[(float(b['root']['low']),float(b['root']['high'])) for b in boxes])


if __name__=='__main__':
    main()
