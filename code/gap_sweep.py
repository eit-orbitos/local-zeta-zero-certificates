"""Matched interior comparison on the middle 31/32 of 1,000 indexed zeta gaps."""
import argparse,csv
from functools import lru_cache
from fractions import Fraction as Q
from math import prod, ceil
from pathlib import Path
from flint import arb, acb, acb_series, ctx
from compare_hermite import hermite
from certify import parabola_min
from lehmer_pair import ball, endpoints

D=56
WIDTHS=[Q(1,8192),Q(1,4096),Q(1,2048),Q(1,1024)]
CAP=WIDTHS[-1]
def falling(j,k):return prod(range(j-k+1,j+1))

class Model:
    def __init__(self,left,right,cap=CAP):
        self.left,self.right=left,right
        self.center=(left+right)/2
        radius=(right-left)/2+cap
        R=4*radius
        T=ball(self.center);Rball=ball(R);half=arb(1)/2
        s0=acb(half,T)
        logpi=arb.pi().log()
        logscale=abs(s0*(s0-1)/2).log()+(s0/2).lgamma().real-half*logpi/2
        # Xi(reflect(s))=conj(Xi(s)). The right half-disk suffices.
        parts=max(1,ceil(R))
        span=Rball/parts
        B=arb(0)
        for i in range(parts):
            sigma=arb(half+(i+arb(1)/2)*span,span/2)
            for j in range(2*parts):
                outer=acb(sigma,arb(T-Rball+(j+arb(1)/2)*span,span/2))
                assert outer.real>0 and outer.imag>0
                bound=abs(outer*(outer-1)/2)*((outer/2).lgamma().real-outer.real*logpi/2-logscale).exp()
                bound*=abs(outer/(outer-1))+abs(outer)/outer.real.lower()
                assert bound.is_finite()
                B=B.max(bound.upper())
        s=acb_series([s0,acb(0,1)],D+1)
        series=s*(s-1)/2*((s/2).lgamma()-s*logpi/2-logscale).exp()*s.zeta()
        assert all(series[j].imag.contains(0) for j in range(D+1))
        co=[series[j].real for j in range(D+1)]
        self.tail=[2*B*falling(D+1,k)/Rball**k/4**(D+1-k) for k in range(5)]
        self.deriv=[[co[j]*falling(j,k) for j in range(k,D+1)] for k in range(2)]
        def bound(k):
            total=sum(abs(co[j])*falling(j,k)*ball(radius)**(j-k) for j in range(k,D+1))
            return endpoints(total+self.tail[k])[1]
        self.M2,self.M4=bound(2),bound(4)
        self.sign=1 if co[0]-self.tail[0]>0 else -1 if co[0]+self.tail[0]<0 else 0
        assert self.sign, 'unresolved center sign'
        self.eval=lru_cache(None)(self._eval)

    def _eval(self,t,k):
        x=ball(t-self.center);v=arb(0)
        for c in reversed(self.deriv[k]):v=v*x+c
        return endpoints(self.sign*v+arb(0,self.tail[k].upper()))

def measure(model,w,method):
    used=[set(),set()]
    def sample(t,k):
        used[k].add(t)
        return model.eval(t,k)
    M=model.M2;target=M*w*w
    stack=[(model.left,model.right,0)];n=0
    status='certified'
    while stack:
        a,b,depth=stack.pop();h=b-a;c=(a+b)/2
        if method=='midpoint':
            val=sample(c,0);slope=sample(c,1)
            L=val[0]-max(map(abs,slope))*h/2-M*h*h/8
        else:
            p=sample(a,0)[0];q=sample(b,0)[0]
            L=parabola_min(p,q,h,M) if method=='chord' else hermite(p,q,sample(a,1)[0],sample(b,1)[1],h,model.M4,target)
        if L>=target:n+=1
        elif depth>=20 or n>=100000:
            status='unresolved';break
        else:stack.extend([(c,b,depth+1),(a,c,depth+1)])
    return [status,n,len(used[0]),len(used[1])]

def main():
    parser=argparse.ArgumentParser();parser.add_argument('out',type=Path);parser.add_argument('--count',type=int,default=1000);parser.add_argument('--wide',action='store_true');args=parser.parse_args()
    widths=WIDTHS+[Q(1,256),Q(1,64),Q(1,32)] if args.wide else WIDTHS
    ctx.prec=128;ctx.cap=D+1
    zeros=acb.zeta_zeros(1,args.count+1)
    # Use dyadic approximations only to define experiment inputs; validate inset.
    heights=[Q(round(float(z.imag)*2**28),2**28) for z in zeros]
    with args.out.open('w',newline='') as out:
        writer=csv.writer(out);writer.writerow(['index','left','right','width','method','status','cells','values','slopes'])
        for i,(l,r) in enumerate(zip(heights,heights[1:]),1):
            inset=(r-l)/64;l,r=l+inset,r-inset
            assert zeros[i-1].imag<ball(l)<ball(r)<zeros[i].imag
            model=Model(l,r,max(widths))
            for width in widths:
                for method in ('midpoint','chord','hermite'):
                    writer.writerow([i,l,r,width,method,*measure(model,width,method)])
            out.flush()
            model.eval.cache_clear()
            if i%100==0:print(i,flush=True)
if __name__=='__main__':main()
