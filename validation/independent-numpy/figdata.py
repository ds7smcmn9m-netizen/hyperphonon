import sys, json, numpy as np, math
sys.path.insert(0, '.')
from lib2g import *
eta=1e-4; out={}
betas=[round(0.5+0.1*i,2) for i in range(26)]
out['betas']=betas; out['win']={}
for (c,L) in (('vertex',3),('face',3),('vertex',4),('face',4),('vertex',5)):
    P=Patch(7,3,L,c); C,A,cen=build(P); nl=2*P.N-len(P.edges)-3
    Db=(eta*P.a**2*(A.T@sp.diags(P.boundary[cen].astype(float))@A)).toarray(); up=[]; flow=[]
    for b in betas:
        l,V=np.linalg.eigh(K_of(P,C,A,cen,eta,b)); lo,u=windows(l,nl); up.append(bw(P,V,u))
        if (c,L)==('vertex',4):
            fb=b*np.einsum('ij,ij->j',V[:,3:3+nl],Db@V[:,3:3+nl])/l[3:3+nl]; flow.append([np.sqrt(l[3:3+nl]).tolist(),fb.tolist()])
    out['win'][f'{c}{L}']={'N':P.N,'up':up}
    if flow: out['flow']=flow
    print(c,L,'done',flush=True)
# sensitivity + scatter for L3 patches
out['sens']={}
for c in ('vertex','face'):
    P=Patch(7,3,3,c); C,A,cen=build(P); nl=2*P.N-len(P.edges)-3
    l,V=np.linalg.eigh(K_of(P,C,A,cen,eta,1.0)); Db=(eta*P.a**2*(A.T@sp.diags(P.boundary[cen].astype(float))@A)).toarray()
    fb=np.einsum('ij,ij->j',V[:,3:3+nl],Db@V[:,3:3+nl])/l[3:3+nl]; wb=(V[0::2,3:3+nl]**2+V[1::2,3:3+nl]**2)[P.boundary].sum(axis=0)
    g=multiplets(l[3:3+nl]); h=3e-4
    lp=np.linalg.eigvalsh(K_of(P,C,A,cen,eta,1+h))[3:3+nl]; lm=np.linalg.eigvalsh(K_of(P,C,A,cen,eta,1-h))[3:3+nl]
    S=[(0.5*np.log(lp[x]).mean()-0.5*np.log(lm[x]).mean())/(math.log(1+h)-math.log(1-h)) for x in g]
    out['sens'][c]={'S':S,'fb':[float(fb[x].mean()) for x in g],'wb':[float(wb[x].mean()) for x in g],'om':[float(np.sqrt(l[3:3+nl][x].mean())) for x in g]}
json.dump(out,open('figdata.json','w'))
