"""Replay two finite zeta cases, comparing cell algorithms on a fixed width target.

Run with standard (non-optimized) Python from any directory. See README.md.
"""
import argparse
from copy import deepcopy
import csv
from fractions import Fraction as Q
from functools import lru_cache
import json
from pathlib import Path
import sys
from time import process_time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'code' / 'legacy'))
from xi_oracle import Oracle
from lehmer_pair import LocalXi, ctx, D
from verify_gap import sqrt_down


def parabola_min(a, b, h, curvature):
    """Sharp axis floor from endpoint lower bounds, a length, and curvature."""
    if h <= 0 or curvature < 0:
        raise ValueError("Invalid interval or curvature")
    k = curvature * h*h / 2
    if not k:
        return min(a, b)
    v = max(Q(0), min(Q(1), (k + a - b)/(2*k)))
    return (1-v)*a + v*b - k*v*(1-v)


def case(name):
    if name not in {'first','lehmer'}:
        raise ValueError('Unknown registered case')
    if name == 'first':
        base = Oracle()
        left, right, M, width, cap = Q(453,32), 21+Q(43,2048), Q(3,100), Q(1,2048), Q(1,4)
        assert base.get('curvature',0,cap)[1] < M
    else:
        ctx.prec, ctx.cap = 160, D+1
        base = LocalXi()
        left, right, M, width, cap = 7005+Q(64,1000), 7005+Q(99,1000), Q(32), Q(1,1024),Q(1,128)
        assert base.curvature < M
    return base, left, right, M, width, cap


def compute(name, method):
    if method not in {'chord','midpoint'}:
        raise ValueError('Unknown subdivision rule')
    start = process_time()
    base, left, right, M, width, cap = case(name)
    counts = dict(real=0, derivative=0)

    @lru_cache(maxsize=None)
    def sample(kind, t):
        counts[kind] += 1
        return base.get(kind,t)

    try:
        accepted = []
        stack = [(left,right)]
        while stack:
            a,b = stack.pop()
            h,mid = b-a,(a+b)/2
            if method == 'chord':
                p,q = -sample('real',a)[1],-sample('real',b)[1]
                L = parabola_min(p,q,h,M)
                inputs = {'left_floor':p,'right_floor':q}
            else:
                val = -sample('real',mid)[1]
                slope = max(map(abs,sample('derivative',mid)))
                L = val - slope*h/2 - M*h*h/8
                inputs = {'center_floor':val,'slope_abs_upper':slope}
            if L > 0 and L >= M * width**2:
                radius = min(cap,sqrt_down(L/M))
                assert radius >= width
                accepted.append(dict(a=a,b=b,L=L,radius=radius,**inputs))
            elif h < Q(1,2**25):
                raise ArithmeticError('Target width unresolved')
            else:
                stack.extend([(mid,b),(a,mid)])
        assert accepted[0]['a']==left and accepted[-1]['b']==right
        assert all(a['b']==b['a'] for a,b in zip(accepted,accepted[1:]))
        return dict(dataset=name,method=method,curvature=M,target_width=width,cap=cap,
                    calls=counts,interval=[left,right],cells=accepted), process_time()-start
    finally:
        if isinstance(base,Oracle):
            base.close()


def verify_chord(record, oracle):
    """Independent data path. Accept use of only the registered domain and curvature."""
    base,left,right,M,width,cap = oracle
    if (Q(record['curvature']),Q(record['target_width']),Q(record['cap'])) != (M,width,cap):
        raise ValueError('Registered parameters mismatch')
    if list(map(Q,record['interval'])) != [left,right] or record['method'] != 'chord':
        raise ValueError('Domain mismatch')
    previous = left

    @lru_cache(maxsize=None)
    def true_floor(t):
        return -base.get('real',t)[1]

    for row in record['cells']:
        a,b,p,q,L,r = [Q(row[k]) for k in ('a','b','left_floor','right_floor','L','radius')]
        if a!=previous or b<=a or b>right:
            raise ValueError('Invalid tiling')
        if p>true_floor(a) or q>true_floor(b):
            raise ValueError('Inflated endpoint floor')
        # Analytically independent minimization path. The affine quadratic reaches
        # its floor at an endpoint or at its sole interior stationary point.
        k=M*(b-a)**2/2
        bcoef=q-p-k
        worst=min(p,q)
        if -2*k < bcoef < 0:
            worst=p-bcoef*bcoef/(4*k)
        if not (0 < L <= worst and width <= r <= cap and M*r*r <= L):
            raise ValueError('Unjustified margin or width')
        previous=b
    if previous!=right:
        raise ValueError('Incomplete tiling')
    return True


def checks(records):
    tests={}
    assert parabola_min(Q(1),Q(1),Q(2),Q(2)) == 0
    tests['equal_endpoints_interior_zero']='PASS'
    assert parabola_min(Q(1),Q(1),Q(2),Q(0)) == 1
    assert parabola_min(Q(1),Q(3),Q(1),Q(1)) == 1
    assert parabola_min(Q(3),Q(1),Q(1),Q(1)) == 1
    tests['zero_curvature_and_both_endpoint_minima']='PASS'
    p,q,h,M=Q(7,8),Q(5,8),Q(2),Q(1)
    k=M*h*h/2
    v=(k+p-q)/(2*k)
    assert 0<v<1 and parabola_min(p,q,h,M)==(1-v)*p+v*q-k*v*(1-v)
    tests['asymmetric_interior_attainment']='PASS'
    for name in ('first','lehmer'):
        oracle=case(name)
        original=next(r for r in records if r['method']=='chord' and r['dataset']==name)
        try:
            assert verify_chord(original,oracle)
            tests[name+'_fresh_endpoint_replay']='PASS'
            modifications=[('incomplete',lambda r:r['cells'].pop()),
                           ('width',lambda r:r['cells'][0].update(radius=Q(1))),
                           ('forged_sample',lambda r:r['cells'][0].update(left_floor=Q(1))),
                           ('curvature',lambda r:r.update(curvature=Q(1,1000)))]
            for label,mutate in modifications:
                r=deepcopy(original); mutate(r)
                try: verify_chord(r,oracle)
                except ValueError: tests[name+'_'+label]='REJECTED_AS_REQUIRED'
                else: raise AssertionError('Invalid witness accepted')
        finally:
            if isinstance(oracle[0],Oracle): oracle[0].close()
    return tests


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'records')
    out=parser.parse_args().output
    out.mkdir(parents=True,exist_ok=True)
    records=[]; summary=[]
    for name in ('first','lehmer'):
        for method in ('midpoint','chord'):
            record,elapsed=compute(name,method)
            records.append(record)
            counts=record['calls']
            summary.append(dict(dataset=name,method=method,cells=len(record['cells']),
                                value_calls=counts['real'],derivative_calls=counts['derivative'],
                                total_calls=sum(counts.values()),target_width=str(record['target_width']),
                                minimum_cell_radius=str(min(c['radius'] for c in record['cells']))))
            print(summary[-1], 'one-run CPU seconds', round(elapsed,4),flush=True)
    tests=checks(records)
    (out/'certificates.json').write_text(json.dumps(records,default=str,indent=2)+'\n')
    (out/'controls.json').write_text(json.dumps(tests,indent=2)+'\n')
    with (out/'metrics.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=summary[0]);writer.writeheader();writer.writerows(summary)
    print(tests)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Run without -O to enable assertions")
    main()
