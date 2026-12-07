"""Certify registered root boxes and the intervening axis gap. No zeta-zero table is read."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import hashlib,json
from xi_oracle import Oracle, ERROR

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'
REG=json.loads((ROOT/'registration.json').read_text())
M=Q(REG['curvature_budget']);A=Q(REG['transverse_cap'])

def parse(q):
    return sum(map(Q,q.split('+')),Q(0))

def sign(interval):
    l,u=interval
    return 1 if l>0 else (-1 if u<0 else 0)

def sqrt_down(v,scale=2**24):
    k=isqrt((v.numerator*scale*scale)//v.denominator)
    return Q(k,scale)

def save(name,value):
    (OUT/name).write_text(json.dumps(value,indent=2,default=str)+'\n')

def boundary(o,low,high,a,eps,curvature=M):
    corners=[(-a,low),(a,low),(a,high),(-a,high)]
    stack=list(zip(corners,corners[1:]+corners[:1]));accepted=[];splits=0
    while stack:
        p,q=stack.pop()
        length=abs(q[0]-p[0])+abs(q[1]-p[1])
        ends=[o.get('derivative',v,h) for h,v in (p,q)]
        b=min(l if eps==1 else -u for l,u in ends)
        margin=b-curvature*length/2
        if margin>0:
            accepted.append({'from':p,'to':q,'floor':margin});continue
        if length<=Q(1,2**20):
            raise ArithmeticError('Boundary hypothesis unproved')
        mid=tuple((u+v)/2 for u,v in zip(p,q))
        stack.extend(((p,mid),(mid,q)));splits+=1
    return {'splits':splits,'segments':accepted,'floor':min(v['floor'] for v in accepted)}

def shrink(o,l,r,a,eps):
    history=[];target=Q(REG['target_bracket_width'])
    if sign(o.get('real',l))!=eps or sign(o.get('real',r))!=-eps:
        raise ArithmeticError('Endpoint signs did not establish a bracket')
    while r-l>target:
        for z in ((2*l+r)/3,(l+2*r)/3):
            sig=sign(o.get('real',z))
            if sig:
                if sig==eps:l=z
                else:r=z
                a=min(a,(r-l)/2)
                history.append([l,r,a]);break
        else:raise ArithmeticError('Oracle precision insufficient; withhold refinement')
    return {'low':l,'high':r,'half_width':a,'steps':len(history),'history':history}

def cover_gap(o,l,r,curvature=M,cap=A):
    accepted=[];stack=[(l,r)]
    while stack:
        low,high=stack.pop();c=(low+high)/2;d=(high-low)/2
        xc=o.get('real',c);prime=o.get('derivative',c)
        L=-xc[1]-max(map(abs,prime))*d-curvature*d*d/2
        if L>0:
            radius=min(cap,sqrt_down(L/curvature))
            if radius<=0:raise ArithmeticError('Finite radius representation exhausted')
            accepted.append({'low':low,'high':high,'axis_margin':L,'radius':radius})
        else:
            if d<Q(1,2**21):raise ArithmeticError('An axis cell is unresolved')
            stack.extend(((c,high),(low,c)))
    accepted.sort(key=lambda a:a['low'])
    assert accepted[0]['low']==l and accepted[-1]['high']==r
    assert all(a['high']==b['low'] for a,b in zip(accepted,accepted[1:]))
    return accepted

def minimal_panels(tolerance,tail=Q(1,10**14)):
    if tolerance<=tail:raise ValueError('target at or below fixed analytic tail')
    # Registered Simpson envelope for |t|<=22, |x|<=1/4.
    C=Q(2,180)*2**4*24*100000*8**4
    def enough(n):return tail+C/n**4 < tolerance
    lo,hi=0,1
    while not enough(2*hi):hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if enough(2*mid):hi=mid
        else:lo=mid
    n=2*hi
    assert enough(n) and (n==2 or not enough(n-2))
    return n

def main():
    OUT.mkdir(exist_ok=True);o=Oracle()
    try:
        curve_bound=o.get('curvature',0,A)
        assert curve_bound[1]<M
        roots=[]
        for k in REG['root_boxes']:
            lo,hi,a=[parse(k[v]) for v in ('low','high','half_width')]
            eps=k['derivative_sign']
            roots.append({'boundary':boundary(o,lo,hi,a,eps),'bracket':shrink(o,lo,hi,a,eps)})
        cells=cover_gap(o,parse(REG['root_boxes'][0]['high']),parse(REG['root_boxes'][1]['low']))
        uniform_width=min(parse(r['half_width']) for r in REG['root_boxes'])
        assert all(v['radius']>=uniform_width for v in cells)
        predictions=[]
        for t in REG['test_heights']:
            axis=o.get('real',t);L=-axis[1];assert L>0
            radius=min(A,sqrt_down(L/M))
            x=Q(int(4096*Q(9,10)*radius),4096)
            assert 0<x<=radius
            predictions.append({'height':t,'axis_margin':L,'radius':radius,'test_offset':x,'promised_floor':L/2})
        save('predictions.json',predictions)
        digest=hashlib.sha256((OUT/'predictions.json').read_bytes()).hexdigest()
        # Direct off-axis evaluations start after the prediction file is finalized.
        tests=[]
        for v in predictions:
            lo,hi=o.get('real',v['height'],v['test_offset'])
            assert -hi>=v['promised_floor']
            tests.append({'height':v['height'],'offset':v['test_offset'],'signed_real_floor':-hi,
                          'claim_met':True,'opposite_offset':'same real part by reflection'})
        M_old=Q(2,180)*2**4*24*50000*8**4
        ntarget=Q(1,4000000)
        nold=min(n for n in range(2,30000,2) if Q(1,10**14)+M_old/n**4<ntarget)
        save('certificate.json',{'status':'PASS','curvature_interval':curve_bound,'oracle_error':ERROR,
                                 'roots':roots,'axis_cover':cells,'joined_uniform_half_width':uniform_width,'registration_sha256':hashlib.sha256((ROOT/'registration.json').read_bytes()).hexdigest(),
                                 'prediction_sha256':digest,'off_axis_checks':tests,'simpson_old_budget_min':nold,
                                 'simpson_22_budget_min':minimal_panels(ntarget)})
        print('root bracket endpoints',[(float(k['bracket']['low']),float(k['bracket']['high']),k['bracket']['steps'],k['boundary']['splits']) for k in roots])
        print('axis cells',len(cells),'minimum radius',float(min(v['radius'] for v in cells)))
        print('probes',[(v['height'],float(v['radius']),float(v['test_offset'])) for v in predictions])
        print('Simpson panel minima',nold,minimal_panels(ntarget))
    finally:o.close()
if __name__=='__main__':main()
