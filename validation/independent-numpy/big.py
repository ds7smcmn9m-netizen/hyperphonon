import sys, json, numpy as np, math, time
sys.path.insert(0, '.')
from hp import *
import scipy.sparse.linalg as sla
eta=1e-4; out={}
for L in (6,7,8):
    t=time.time(); P=Patch(7,3,L,'vertex'); C=compat(P); A,cen=angles(P); N=P.N; E=len(P.edges); nl=2*N-E-3
    K=(C.T@C+eta*P.a**2*(A.T@A)).tocsc()
    lo=sla.eigsh(K,k=44,sigma=-1e-9,which='LM',return_eigenvectors=True); order=np.argsort(lo[0]); lam=lo[0][order]; V=lo[1][:,order]
    # project rigid motions out of the low set and take the softest pair
    Q=rigid(P); nz=int((lam<1e-9).sum())
    Vs=V[:,3:5]-Q@(Q.T@V[:,3:5]); Vs,_=np.linalg.qr(Vs); w=(Vs[0::2]**2+Vs[1::2]**2)[P.boundary].sum()/2
    a=sla.eigsh(K,k=6,sigma=0.004,which='LM',return_eigenvectors=False); b=sla.eigsh(K,k=6,sigma=0.03,which='LM',return_eigenvectors=False); top=math.sqrt(max(x for x in a if x<0.01)); nxt=math.sqrt(min(x for x in b if x>0.01))
    out[L]=dict(N=N,E=E,lifted=nl,below1e9=nz,om_min=float(math.sqrt(lam[3])),om_top=top,om_next=nxt,soft_bw=float(w),bfrac=float(P.boundary.mean()),rigid3=[float(x) for x in lam[:3]])
    print(L,out[L],round(time.time()-t),'s',flush=True)
json.dump(out,open('big.json','w'),indent=1)
