"""Check witness geometry and all four bracket endpoints by a separate L-value routine."""
from fractions import Fraction as Q
from pathlib import Path
import json, sys
from functools import lru_cache
from flint import arb,acb,ctx,dirichlet_char
def ball(x):
    return arb(x.numerator)/x.denominator
def check(data):
    assert data['conductor']==400031 and data['parity']=='odd'
    assert Q(data['width'])==Q(1,4096) and Q(data['curvature'])==22
    ctx.prec=88
    q=data['conductor'];chi=dirichlet_char(q,q-1)
    assert chi.conductor()==q and chi.is_real() and chi.parity()==1
    @lru_cache(None)
    def direct(t):
        s=acb(arb(1)/2,ball(t))
        v=((s+1)/2*(arb(q)/arb.pi()).log()).exp()*((s+1)/2).gamma()*chi.l(s)/q
        assert v.imag.contains(0)
        return v.real
    endpoint_values=[]
    for box in data['boxes']:
        for height_key,value_key in [('low','left_value'),('high','right_value')]:
            v=direct(Q(box[height_key]))
            lo,hi=map(Q,box[value_key])
            assert ball(lo)<v<ball(hi)
            endpoint_values.append([box[height_key],str(v)])
    prev=Q(data['boxes'][0]['high'])
    for cell in data['cells']:
        a,b,p,qv,f=map(Q,(cell[k] for k in ('l','r','p','q','floor')))
        assert prev==a<b and -direct(a)>ball(p) and -direct(b)>ball(qv)
        k=Q(22,2)*(b-a)**2
        candidates=[p,qv];d=qv-p-k
        if -2*k<d<0:candidates.append(p-d*d/(4*k))
        assert min(candidates)>=f>=22*Q(1,4096)**2
        prev=b
    assert prev==Q(data['boxes'][1]['low'])
    return {'box_values':endpoint_values,'distinct_direct_heights':direct.cache_info().currsize,'cells_checked':len(data['cells'])}
if __name__=='__main__':
    path=Path(sys.argv[1])
    print(json.dumps(check(json.loads(path.read_text())),indent=2))
