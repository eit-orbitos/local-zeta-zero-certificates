"""Directed interval evaluation of Re xi, Im xi' and a second derivative majorant."""
from fractions import Fraction as Q
import ctypes as C
from functools import lru_cache
import mpfi_base as m

SPAN=2
PANELS=256
DEGREE=15
TOTAL_NODES=DEGREE*PANELS
# Interpolating one panel gives |f - p| <= sup|f^(16)| H^16/16!.
ERROR=Q(1,10**14) + 2*100000*(Q(8*SPAN,PANELS)**(DEGREE+1))

def weights(k):
    """Integrate cardinal polynomials over [0,1] at nodes j/k."""
    result=[]
    for j in range(k+1):
        poly=[Q(1)]
        for i in range(k+1):
            if i==j: continue
            new=[Q(0)]*(len(poly)+1)
            for n,v in enumerate(poly):
                new[n]-=v*i/(j-i)
                new[n+1]+=v*k/(j-i)
            poly=new
        result.append(sum(v/(i+1) for i,v in enumerate(poly)))
    for power in range(k+1):
        assert sum(v*Q(j,k)**power for j,v in enumerate(result)) == Q(1,power+1)
    return result

def rational(dst,q):
    q=Q(q)
    if q.numerator.bit_length()>62 or q.denominator.bit_length()>62:
        raise ValueError("Rational exceeds the binding range")
    m.set_int(dst,q.numerator)
    m.divide(dst,dst,q.denominator)

class Oracle:
    def __init__(self, panels=PANELS, degree=DEGREE, fourth_bound=None):
        if degree not in (2, 15) or panels < 1:
            raise ValueError("Unsupported quadrature configuration")
        if degree == 2 and (fourth_bound is None or fourth_bound <= 0):
            raise ValueError("Simpson needs a positive fourth derivative bound")
        nodes = degree * panels
        tail = Q(1,10**14)
        self.error = (tail + Q(2,180)*Q(2,nodes)**4*fourth_bound if degree == 2
                      else tail + 200000*Q(16,panels)**16)
        self.evaluations = 0
        self.cells=[]
        def cell():
            c=m.Interval();m.init(c,160);m.set_int(c,0);self.cells.append(c);return c
        self.u=[];self.wk=[]
        self.scratch=[cell() for _ in range(13)]
        p,base,q,term,kernel,tmp,six,factor=self.scratch[:8]
        wm=weights(degree)
        w=[Q(0)]*(nodes+1)
        for panel in range(panels):
            for j,value in enumerate(wm):
                w[panel*degree+j]+=value*Q(SPAN,panels)
        m.pi_value(p);m.set_int(six,6)
        for j,v in enumerate(w):
            u=cell(); weighted=cell()
            self.u.append(u);self.wk.append(weighted)
            rational(u,Q(SPAN*j,nodes))
            m.scale(tmp,u,2);m.exp(tmp,tmp);m.mul(base,tmp,p);m.set_int(kernel,0)
            for n in range(1,5):
                m.scale(q,base,n*n);m.scale(term,q,4);m.sub(term,term,six)
                m.mul(term,term,q);m.minus(tmp,q);m.exp(tmp,tmp);m.mul(term,term,tmp);m.add(kernel,kernel,term)
            m.divide(tmp,u,2);m.exp(tmp,tmp);m.mul(kernel,kernel,tmp);m.scale(kernel,kernel,2)
            rational(factor,v);m.mul(weighted,factor,kernel)

    @lru_cache(maxsize=None)
    def get(self,kind,t,x=Q(0)):
        self.evaluations += 1
        t,x=Q(t),abs(Q(x))
        if x>Q(1,4) or abs(t)>22 or kind not in ('real','derivative','curvature'):
            raise ValueError("Unregistered oracle domain or function")
        factor,angle,term,total,xt,tt,cross=self.scratch[:7]
        rational(tt,t);rational(xt,x);m.set_int(total,0)
        for u,w in zip(self.u,self.wk):
            if kind=='curvature':
                m.mul(factor,u,u)
            else:
                m.mul(angle,tt,u)
                if kind=='real':
                    m.cos(factor,angle)
                else:
                    m.sin(factor,angle);m.mul(factor,factor,u)
            if x:
                m.mul(cross,xt,u);m.cosh(cross,cross);m.mul(factor,factor,cross)
            m.mul(term,w,factor);m.add(total,total,term)
        if m.is_nan(total) or not m.bounded(total):
            raise ArithmeticError("Unbounded interval")
        # Directed IEEE binary64 endpoints converted exactly, then widened by rational errors.
        lo=Q.from_float(m.mpfr.mpfr_get_d(C.byref(total.left),3))-self.error
        hi=Q.from_float(m.mpfr.mpfr_get_d(C.byref(total.right),2))+self.error
        return lo,hi

    def close(self):
        self.get.cache_clear()
        for cell in self.cells: m.clear(cell)
        self.cells=[]
