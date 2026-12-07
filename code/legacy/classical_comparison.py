"""Local argument-principle winding and independent full-strip counts for the low gap."""
import json
from fractions import Fraction as Q
from pathlib import Path
from time import process_time
from flint import acb, arb, arb_series, ctx
from lehmer_pair import ball, exact
from verify_gap import REG, parse

ROOT=Path(__file__).resolve().parents[1]
ctx.prec=160


def halfplane(image, a, b):
    for j, component in enumerate((image.real,image.imag)):
        if component > 0 and min(a[j],b[j])>0:
            return True
        if component < 0 and max(a[j],b[j])<0:
            return True
    return False


def winding(a,b,radius):
    left,right=Q(1,2)-radius,Q(1,2)+radius
    corners=[(left,a),(right,a),(right,b),(left,b)]
    vertices={}
    def point(s):
        if s not in vertices:
            v=acb(ball(s[0]),ball(s[1])).zeta()
            vertices[s]=(exact(v.real.mid()),exact(v.imag.mid()))
        return vertices[s]
    segments=[]
    calls=0
    def visit(p,q,depth):
        nonlocal calls
        mid=tuple((u+v)/2 for u,v in zip(p,q))
        rectangle=acb(*(arb(ball(m),ball(abs(v-u)/2)) for u,v,m in zip(p,q,mid)))
        image=rectangle.zeta()
        calls+=1
        u,v=point(p),point(q)
        if image.is_finite() and halfplane(image,u,v):
            segments.append((u,v))
            return
        if depth>=45:
            raise ArithmeticError('Contour enclosure unresolved')
        visit(p,mid,depth+1)
        visit(mid,q,depth+1)
    for p,q in zip(corners,corners[1:]+corners[:1]):
        visit(p,q,0)
    result=0
    for (x,y),(u,v) in segments:
        cross=x*v-y*u
        if y<=0<v and cross>0:
            result+=1
        elif v<=0<y and cross<0:
            result-=1
    return dict(count=result,segment_images=calls,vertices=len(vertices),accepted=len(segments))


def hardy_sign(q):
    a=arb_series([ball(q)],1).riemann_siegel_z()[0]
    if a>0: return 1
    if a<0: return -1
    raise ArithmeticError('Inconclusive Hardy Z sign')


def roots(bounds):
    out=[]
    for l,r in bounds:
        left,right=hardy_sign(l),hardy_sign(r)
        assert left*right<0
        while r-l>Q(REG['target_bracket_width']):
            u=(2*l+r)/3
            v=hardy_sign(u)
            if v==left:l=u
            else:r=u
        out.append([l,r])
    return out


def one(method):
    start=process_time()
    boxes=[(parse(b['low']),parse(b['high'])) for b in REG['root_boxes']]
    cuts=[p for b in boxes for p in b]
    if method=='contour':
        regions=[(cuts[0],cuts[1],Q(1,64)),(cuts[1],cuts[2],Q(1,2048)),
                 (cuts[2],cuts[3],Q(1,2048))]
        details=[winding(*region) for region in regions]
        counts=[b['count'] for b in details]
    else:
        values=[ball(q).zeta_nzeros().unique_fmpz() for q in cuts]
        assert all(v is not None for v in values)
        details=list(map(int,values))
        counts=[b-a for a,b in zip(details,details[1:])]
    assert counts==[1,0,1]
    brackets=roots(boxes)
    return dict(method=method,counts=counts,details=details,root_brackets=brackets,
                cpu_seconds=process_time()-start)


if __name__=='__main__':
    rows=[one(m) for m in ('contour','strip_count','strip_count','contour','contour','strip_count')]
    (ROOT/'results'/'classical_comparison.json').write_text(json.dumps(rows,indent=2,default=str)+'\n')
    print([(v['method'],v['cpu_seconds']) for v in rows], rows[0]['details'])
