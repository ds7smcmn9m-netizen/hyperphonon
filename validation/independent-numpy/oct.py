import sys, json, numpy as np, math
sys.path.insert(0, '.')
from lib2g import *
eta=1e-4; out={}
for L in (3,4):
    P=Patch(8,3,L,'vertex'); C,A,cen=build(P); nl=2*P.N-len(P.edges)-3; r={}
    for b in (0.5,1.0,2.0):
        l,V=np.linalg.eigh(K_of(P,C,A,cen,eta,b)); lo,up=windows(l,nl); r[b]=dict(up=bw(P,V,up),soft=bw(P,V,np.array([3,4])),om_min=float(np.sqrt(l[3])))
    out[P.N]=dict(bfrac=float(P.boundary.mean()),sweep=r,shift=100*(r[2.0]['om_min']/r[0.5]['om_min']-1)); print(P.N,out[P.N],flush=True)
json.dump(out,open('oct.json','w'),indent=1)
