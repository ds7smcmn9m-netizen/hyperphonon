"""High-precision bulk moments using exact q-fold local tangent directions.

This optional validation utility does not modify the Python Hyperphonon program.
The graph and cyclic direction labels come from the browser generator. In a
frame aligned with one incident bond, the q tangent directions are exactly the
qth roots of unity; Decimal arithmetic then removes coordinate-roundoff from
the stiffness coefficients. Compute <K^(2t)> from ||K^t e||^2 and odd moments
from adjacent iterates, so eight sparse actions suffice through order sixteen.
"""
import argparse
import csv
import json
import math
import time
from decimal import Decimal as D, localcontext
from pathlib import Path


def decimal_pi(precision):
    with localcontext() as ctx:
        ctx.prec = precision+10
        a, b, t, p = D(1), D(1)/D(2).sqrt(), D(1)/4, D(1)
        for _ in range(9):
            an = (a+b)/2
            b = (a*b).sqrt()
            t -= p*(a-an)**2
            a = an
            p *= 2
        return +(a+b)**2/(4*t)


def decimal_sincos(x, precision):
    with localcontext() as ctx:
        ctx.prec = precision+8
        pi = decimal_pi(precision)
        while x > pi: x -= 2*pi
        s, c, st, ct = x, D(1), x, D(1)
        for n in range(1,precision*2):
            st *= -x*x/D((2*n)*(2*n+1))
            ct *= -x*x/D((2*n-1)*(2*n))
            s += st
            c += ct
            if max(abs(st),abs(ct)) < D(10)**(-precision-5): break
        return +s, +c


def exact_moments(g, precision=80):
    q = g['q']; z = [complex(*v) for v in g['z']]
    nn = [[] for _ in z]
    for i,j in g['edges']: nn[i].append(j); nn[j].append(i)
    def angle(i,j):
        v = (z[j]-z[i])/(1-z[i].conjugate()*z[j])
        return math.atan2(v.imag,v.real)
    labels = {}; error = 0
    for i,neighbors in enumerate(nn):
        ref = angle(i,neighbors[0])
        for j in neighbors:
            turns = (angle(i,j)-ref)*q/(2*math.pi)
            k = round(turns)
            error = max(error,abs(turns-k)*2*math.pi/q)
            labels[i,j] = k%q
    assert error < 1e-7, 'The graph fails regular bond-angle validation.'
    with localcontext() as ctx:
        ctx.prec = precision
        pi = decimal_pi(precision)
        roots = [decimal_sincos(2*pi*k/q,precision) for k in range(q)]
        edges=[]
        for i,j in g['edges']:
            si,ci=roots[labels[i,j]];sj,cj=roots[labels[j,i]]
            edges.append((i,j,-ci,-si,-cj,-sj))
        zero=(D(0),)*4
        def action(v):
            out={}
            for i,j,a,b,c,d in edges:
                vi=v.get(i);vj=v.get(j)
                if vi is None and vj is None: continue
                x,y=vi or zero,vj or zero
                s0=a*x[0]+b*x[2]+c*y[0]+d*y[2]
                s1=a*x[1]+b*x[3]+c*y[1]+d*y[3]
                oi=out.setdefault(i,[D(0)]*4);oj=out.setdefault(j,[D(0)]*4)
                oi[0]+=a*s0;oi[1]+=a*s1;oi[2]+=b*s0;oi[3]+=b*s1
                oj[0]+=c*s0;oj[1]+=c*s1;oj[2]+=d*s0;oj[3]+=d*s1
            return out
        def inner(a,b):
            return sum((sum(x*y for x,y in zip(v,b.get(i,zero))) for i,v in a.items()),D(0))/2
        v={0:(D(1),D(0),D(0),D(1))};mu=[D(1)]
        for order in range(1,9):
            w=action(v)
            mu.append(inner(v,w));mu.append(inner(w,w));v=w
        return [str(+x) for x in mu],error


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('patches',type=Path)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    cases=json.loads(args.patches.read_text())
    g=next(x['patch'] for x in cases if x['center']=='vertex' and x['layers']==8)
    result={'method':'Exact qth-root local bond directions; Gram actions; two-component trace.', 'q':g['q'],'sites':len(g['z']), 'safe_max_order':16,'runs':[]}
    for digits in [50,80]:
        start=time.time();mu,error=exact_moments(g,digits)
        result['runs'].append(dict(decimal_digits=digits,moments=mu,max_direction_label_residual=error,seconds=time.time()-start))
        print('precision',digits,'seconds',round(time.time()-start,3),flush=True)
    with localcontext() as ctx:
        ctx.prec=45
        diff=max(abs(D(a)-D(b))/max(D(1),abs(D(b))) for a,b in zip(result['runs'][0]['moments'],result['runs'][1]['moments']))
        result['relative_difference_50_vs_80']=str(diff)
    (args.out/'exact-moments.json').write_text(json.dumps(result,indent=2))
    with (args.out/'exact-moments.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['order','mu_50_digits','mu_80_digits'])
        w.writerows((i,a,b) for i,(a,b) in enumerate(zip(result['runs'][0]['moments'],result['runs'][1]['moments'])))
    print('50/80 digit relative discrepancy:',diff,flush=True)


if __name__=='__main__':main()
