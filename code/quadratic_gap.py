"""Enclose two simple zeros and the intervening tube for chi=(./400031)."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt, ceil, sqrt
from pathlib import Path
import json, sys
from flint import arb, ctx
from certify import parabola_min
from lehmer_pair import ball, endpoints
from xi_oracle import weights

q=400031
N=4000
panels=576
degree=15
mesh=64*degree
A=Q(1,256)
width=Q(1,4096)
M=Q(22)
# Uniform error for Y and Y'. See the analytic derivation in the manuscript.
error=Q(1,10**9)

def nodes():
    assert q%4==3 and all(q%i for i in range(2,isqrt(q)+1))
    assert 8/(arb.pi()*(ball(Q(1,2)-A))**3) < ball(M)
    # Finite-sum bound on all 1/4-disks about [0,9].
    B=4*arb(N*(N+1)//2)/q*(arb(111)/8).exp()*(arb(1)/4).exp()*10
    assert 9*B*arb(1)/16**16 + arb('1e-48') < ball(error)
    sign=[0]+[1 if pow(n,(q-1)//2,q)==1 else -1 for n in range(1,N+1)]
    w=[Q(0)]*(panels*degree+1)
    for panel in range(panels):
        for k,c in enumerate(weights_cached):
            w[panel*degree+k]+=c/64
    coefficients=[]
    for j,wj in enumerate(w):
        u=arb(j)/mesh
        b=arb.pi()*(2*u).exp()/q
        # Floating arithmetic only selects a cutoff; validate the tail with balls.
        nstop=min(N,ceil(sqrt(125/float(b)))+1)
        term=(-b).exp();step=(-3*b).exp();ratio=(-2*b).exp();s=arb(0)
        for n in range(1,nstop+1):
            s+=sign[n]*n*term
            term*=step
            step*=ratio
        if nstop<N:
            remainder=(-b*nstop**2).exp()/b
            s+=arb(0,remainder.upper())
        coefficients.append(4*ball(wj)/q*(3*u/2).exp()*s)
    return coefficients

weights_cached=weights(degree)

def verify(output):
    ctx.prec=112
    coeff=nodes()
    @lru_cache(None)
    def evaluate(height,order):
        assert 0<=height<=1 and order in (0,1)
        delta=ball(height)/mesh
        # Evaluating at independent node arguments avoids cumulative wrapping.
        s=arb(0)
        for j,c in enumerate(coeff):
            a=j*delta
            s+=c*(a.cos() if order==0 else -a.sin()*j/mesh)
        lo,hi=endpoints(s)
        return lo-error,hi+error
    boxes=[(Q(5325,10000),Q(5327,10000),-1),(Q(9728,10000),Q(9730,10000),1)]
    roots=[]
    for l,r,sign in boxes:
        left=evaluate(l,0);right=evaluate(r,0);d=evaluate((l+r)/2,1)
        assert left[1]<0<right[0] if sign==1 else right[1]<0<left[0]
        floor=min(sign*x for x in d)-M*(width+(r-l)/2)
        assert floor>0
        roots.append(dict(low=l,high=r,left_value=left,right_value=right,axis_slope=d,derivative_floor=floor))
    st=[(boxes[0][1],boxes[1][0])];cells=[]
    while st:
        l,r=st.pop();h=r-l
        p,qv=-evaluate(l,0)[1],-evaluate(r,0)[1]
        L=parabola_min(p,qv,h,M)
        if L>=M*width**2:
            cells.append(dict(l=l,r=r,p=p,q=qv,floor=L))
        else:
            assert h>Q(1,2**24)
            mid=(l+r)/2;st.extend([(mid,r),(l,mid)])
    assert cells[0]['l']==boxes[0][1] and cells[-1]['r']==boxes[1][0]
    assert all(a['r']==b['l'] for a,b in zip(cells,cells[1:]))
    record=dict(conductor=q,parity='odd',width=width,curvature=M,uniform_oracle_error=error,
                boxes=roots,cells=cells,minimum_cell_floor=min(c['floor'] for c in cells))
    output.write_text(json.dumps(record,default=str,indent=2)+'\n')
    print('conductor',q,'cells',len(cells),'floor',float(record['minimum_cell_floor']))
if __name__=='__main__':verify(Path(sys.argv[1]))
