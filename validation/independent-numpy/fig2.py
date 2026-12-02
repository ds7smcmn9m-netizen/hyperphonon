import sys, json, numpy as np; sys.path.insert(0, '.')
from lib2g import *
from figstyle import *
from matplotlib.lines import Line2D
C2=json.load(open('check2.json')); B=json.load(open('big.json')); DJ=json.load(open('dis.json')); C5=json.load(open('check5.json'))
P=Patch(7,3,5,'vertex'); C,A,cen=build(P); lam=np.linalg.eigvalsh(K_of(P,C,A,cen,1e-4)); om=np.sqrt(np.maximum(lam,0)); n=len(om)
fig=plt.figure(figsize=(6.5,4.7)); gs=fig.add_gridspec(2,2,height_ratios=[1.25,1])
ax=fig.add_subplot(gs[0,0]); tag(ax,'(a)',-0.2,1.03)
ax.axvspan(0.0394629,0.245822,color=TEAL,alpha=0.12,lw=0); ax.step(np.concatenate([[0],om]),np.concatenate([[0],np.arange(1,n+1)/n]),where='post',color=TEAL,lw=1.5)
ax.set_xlim(0,0.36); ax.set_ylim(0,0.42); ax.set_xlabel(r'$\Omega$'); ax.set_ylabel(r'$C_{N}(\Omega)$'); ax.text(0.142,0.3,'959 / 2642',ha='center',fontsize=9)
ax=fig.add_subplot(gs[0,1]); tag(ax,'(b)',-0.2,1.03)
V={181:C2['73 vertex L3 N181 min,top,next'],496:C2['73 vertex L4 N496 min,top,next'],1321:C2['73 vertex L5 N1321 min,top,next']}
for L in ('6','7','8'): V[B[L]['N']]=[B[L]['om_min'],B[L]['om_top'],B[L]['om_next']]
F={315:C2['73 face L3 N315 min,top,next'],847:C2['73 face L4 N847 min,top,next']}
for D,col,mk in ((V,TEAL,'o'),(F,RUST,'s')):
    N=sorted(D)
    for k,ls in ((0,'-'),(1,'--'),(2,':')): ax.loglog(N,[D[x][k] for x in N],ls,color=col,marker=mk,ms=3.5,lw=1.3)
ax.set_xlabel('Sites $N$'); ax.set_ylabel(r'$\Omega$'); ax.set_ylim(3e-7,1.2); ax.set_xlim(130,90000)
ax.text(30000,0.2,r'$\Omega_{\mathrm{next}}$',fontsize=8.5,va='center'); ax.text(30000,0.04,r'$\Omega_{\mathrm{top}}$',fontsize=8.5,va='center'); ax.text(30000,9e-7,r'$\Omega_{\mathrm{min}}$',fontsize=8.5,va='center')
ax.legend(handles=[Line2D([],[],color=TEAL,marker='o',ms=4,label='Vertex-centered'),Line2D([],[],color=RUST,marker='s',ms=4,label='Face-centered')],loc='lower left')
ax=fig.add_subplot(gs[1,:]); tag(ax,'(c)',-0.085,1.03)
x=np.arange(3); v=[3,144,18]; f=[3,241,32]
b1=ax.bar(x-0.17,v,0.32,color=TEAL,label='Vertex-centered, N = 496'); b2=ax.bar(x+0.17,f,0.32,color=RUST,label='Face-centered, N = 847')
for bars in (b1,b2):
    for r in bars: ax.text(r.get_x()+r.get_width()/2,r.get_height()+5,str(int(r.get_height())),ha='center',fontsize=8.5)
ax.axhline(3,color=GRAY,ls=':',lw=0.9); ax.set_xticks(x); ax.set_xticklabels(['All angles','Interior-centered only','Boundary-centered only']); ax.set_ylabel('Zero modes $Z$'); ax.set_ylim(0,280); ax.legend(loc='upper left')
fig.tight_layout(w_pad=2.0,h_pad=1.4); fig.savefig('out/fig2_rigidity.png'); plt.close(fig)

# Supplementary: disorder and octagonal control
O=json.load(open('oct.json'))
fig,axs=plt.subplots(1,2,figsize=(6.5,2.85))
ax=axs[0]; tag(ax,'(a)',-0.2,1.03)
for c,col,mk,dx in (('vertex',TEAL,'o',-0.035),('face',RUST,'s',0.035)):
    rows=DJ[c]['rows']
    for b in (0.5,1,2):
        y=[r['upperWeight'] for r in rows if r['beta']==b]; ax.scatter(np.full(len(y),b+dx)+np.linspace(-0.012,0.012,len(y)),y,s=7,c=col,marker=mk,alpha=0.6,linewidths=0)
    ax.plot([b+dx for b in (0.5,1,2)],[s['mean'] for s in DJ[c]['summary']],'-' if c=='vertex' else '--',color=col,marker=mk,ms=4,mfc='white',lw=1.1,label=f"{c.capitalize()}, N = {181 if c=='vertex' else 315}")
ax.set_xlabel(r'Boundary multiplier $\beta$'); ax.set_ylabel(r'Upper-window $W_{b}$'); ax.set_ylim(0,1.03); ax.set_xticks([0.5,1,2]); ax.legend(loc='upper left')
ax=axs[1]; tag(ax,'(b)',-0.2,1.03)
R8=[r for r in []]
import subprocess
S=json.load(open('../../results/manuscript.json')) if False else None
for key,col,mk,ls in (('83 vertex N91 up_bw',TEAL,'o','-'),('83 face N200 up_bw',RUST,'s','--')):
    d=C2[key]; ax.plot([0.5,1,2],[d['0.5'],d['1.0'],d['2.0']],ls,color=col,marker=mk,ms=4,label=f"{'Vertex' if 'vertex' in key else 'Face'}, N = {key.split('N')[1].split()[0]}")
for N,al in (('361',0.55),('1369',1.0)):
    d=O[N]['sweep']; ax.plot([0.5,1,2],[d['0.5']['up'],d['1.0']['up'],d['2.0']['up']],':',color=INK,alpha=al,marker='^',ms=4,label=f"Vertex, N = {N}")
ax.set_xlabel(r'Boundary multiplier $\beta$'); ax.set_ylabel(r'Upper-window $W_{b}$'); ax.set_ylim(0,1.03); ax.set_xticks([0.5,1,2]); ax.legend(loc='lower right',fontsize=7.5)
fig.tight_layout(w_pad=2.0); fig.savefig('out/figS4_disorder_octagon.png'); plt.close(fig); print('ok')
