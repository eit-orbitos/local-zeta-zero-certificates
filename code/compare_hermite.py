"""Reproduce the matched interior construction benchmark. Run with assertions on."""
import csv
import itertools
import json
import platform
from fractions import Fraction as Q
from functools import lru_cache
from math import prod, comb
from pathlib import Path
from time import perf_counter
from certify import case, parabola_min, Oracle, sqrt_down
from lehmer_pair import tail, ball, endpoints, D, r
from xi_oracle import m, rational

def fourth(base):
    if isinstance(base, Oracle):
        # At real u, u^4 <= 32 u^2 cosh(u/4). RC2 bounds the two omitted
        # kernel tails for that positive curvature integrand by 1e-14.
        # On the complex quadrature disks, |u|^4 <= (2+1/8)^4 < 48.
        term,total=base.scratch[:2]
        m.set_int(total,0)
        for u,w in zip(base.u,base.wk):
            m.mul(term,u,u)
            m.mul(term,term,term)
            m.mul(term,term,w)
            m.add(total,total,term)
        import ctypes
        upper=Q.from_float(m.mpfr.mpfr_get_d(ctypes.byref(total.right),2))
        return upper + base.error + Q(31,10**14)
    s=sum(prod(range(j-3,j+1))*abs(base.coef[j])*ball(r)**(j-4) for j in range(4,D+1))
    return endpoints(s)[1]+tail(4)

def split(c):
    rows=[c]
    while len(rows[-1])>1:
        v=rows[-1]
        rows.append([(a+b)/2 for a,b in zip(v,v[1:])])
    return [v[0] for v in rows],[v[-1] for v in reversed(rows)]

def certified_floor(c, target, depth=6):
    lo=min(c)
    if lo>=target or depth==0 or min(c[0],c[-1])<target:
        return lo
    left,right=split(c)
    return min(certified_floor(left,target,depth-1), certified_floor(right,target,depth-1))

def hermite(p,q,sleft,sright,h,m4,target):
    # For Y=-X the returned derivative is Im F' = Y'. The lower cubic
    # uses the lower left slope and upper right slope (negative right basis).
    b=[p,p+h*sleft/3,q-h*sright/3,q]
    c=[b[0]]+[Q(j,4)*b[j-1]+Q(4-j,4)*b[j] for j in (1,2,3)]+[b[-1]]
    c[2]-=m4*h**4/144
    return certified_floor(c,target)

def run(name,method,factor):
    start=perf_counter()
    base,left,right,M,w,cap=case(name)
    try:
        w*=factor
        assert w<=cap
        m4=fourth(base) if method=='hermite' else 0
        count={'real':0,'derivative':0}
        @lru_cache(None)
        def sample(kind,t):
            count[kind]+=1
            return base.get(kind,t)
        stack=[(left,right)];cells=0;target=M*w*w
        while stack:
            a,b=stack.pop();h=b-a;mid=(a+b)/2
            if method=='midpoint':
                floor=-sample('real',mid)[1]-max(map(abs,sample('derivative',mid)))*h/2-M*h*h/8
            else:
                p,q=(-sample('real',u)[1] for u in (a,b))
                if method=='chord':
                    floor=parabola_min(p,q,h,M)
                else:
                    floor=hermite(p,q,sample('derivative',a)[0],sample('derivative',b)[1],h,m4,target)
            if floor>=target and floor>0:
                assert min(cap,sqrt_down(floor/M))>=w
                cells+=1
            elif h<Q(1,2**25):
                raise ArithmeticError('unresolved target')
            else:
                stack.extend([(mid,b),(a,mid)])
        elapsed=perf_counter()-start
        return dict(gap=name,method=method,width=str(w),cells=cells,values=count['real'],
                    derivatives=count['derivative'],seconds=elapsed,M4=str(m4))
    finally:
        if isinstance(base,Oracle):base.close()

def main():
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('out',type=Path);ap.add_argument('--repeats',type=int,default=3);ap.add_argument('--factor',type=Q,default=Q(1))
    args=ap.parse_args()
    assert hermite(Q(1),Q(1),Q(0),Q(0),Q(1),Q(0),Q(1))==1
    # f=1-16*v^2*(1-v)^2 attains zero at mid; its 4th derivative is -384.
    assert hermite(Q(1),Q(1),Q(0),Q(0),Q(1),Q(384),Q(1,1000))<=0
    # The zero fourth derivative case reproduces the line with slope -1.
    assert hermite(Q(2),Q(1),Q(-1),Q(-1),Q(1),Q(0),Q(1))==1
    names=['midpoint','chord','hermite']
    with args.out.open('w',newline='') as stream:
        writer=None
        for trial in range(args.repeats):
            for gap in ['first','lehmer']:
                for method in names[trial%3:]+names[:trial%3]:
                    row=run(gap,method,args.factor);row['trial']=trial+1
                    if writer is None:
                        writer=csv.DictWriter(stream,fieldnames=row);writer.writeheader()
                    writer.writerow(row);stream.flush()
                    print(gap,method,row['values'],row['derivatives'],round(row['seconds'],3),flush=True)
if __name__=='__main__':main()
