import sys, json, numpy as np, math
sys.path.insert(0, '.')
from hp import *
from math import comb
exec('#'+open('check3.py').read().split('# ---------- local moments')[1].split("P8 = Patch")[0])
P9=Patch(3,7,9,'vertex',mode='ball'); etas=[0,0.001,0.003,0.01,0.03,0.1]; res={'etas':etas,'fits':[],'counts':{}}
for e in etas:
    mu,H=moments(P9,e,16); res['fits'].append({f'{w}{n}':fit(mu,H,n,w) for w in ('profile','equal') for n in (14,15,16)})
for c in ('vertex','face'):
    P=Patch(3,7,5,c); C=compat(P); A,cen=angles(P); rows=[]
    for e,f in zip(etas,res['fits']):
        K=(C.T@C+e*P.a**2*(A.T@A)).toarray(); om=np.sqrt(np.maximum(np.linalg.eigvalsh((K+K.T)/2),0)); n=2*P.N
        rows.append({'fixed':float((om<0.795).mean()),'fit':float((om<f['profile15']).mean()),'lo':float((om<min(f.values())).mean()),'hi':float((om<max(f.values())).mean()),'softest':float(om[3])})
    res['counts'][c]={'N':P.N,'rows':rows}
json.dump(res,open('figdata37.json','w'),indent=1); print(json.dumps(res['counts'])[:900])
