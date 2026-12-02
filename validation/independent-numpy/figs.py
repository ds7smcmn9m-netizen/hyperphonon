import sys, json, numpy as np; sys.path.insert(0, '.')
from figstyle import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
D=json.load(open('figdata.json')); C5=json.load(open('check5.json')); T=json.load(open('figdata37.json'))
cm=LinearSegmentedColormap.from_list('tr',[TEAL,'#c9cfcc',RUST])
# ---------------- Fig 3: boundary tuning in {7,3}
fig,axs=plt.subplots(2,2,figsize=(6.5,5.3)); b=np.array(D['betas'])
ax=axs[0,0]; tag(ax,'(a)')
sty={'vertex3':(TEAL,'o',0.45,'-'),'vertex4':(TEAL,'o',0.7,'-'),'vertex5':(TEAL,'o',1,'-'),'face3':(RUST,'s',0.5,'--'),'face4':(RUST,'s',1,'--')}
for k,(col,mk,al,ls) in sty.items():
    w=D['win'][k]; ax.plot(b,w['up'],ls,color=col,alpha=al,marker=mk,ms=3,lw=1.3,label=f"{'Vertex' if k[0]=='v' else 'Face'}, N = {w['N']}")
ax.axhline(0.625,color=GRAY,lw=0.8,ls=':'); ax.text(3.0,0.645,'outer-shell share of sites',ha='right',fontsize=7.5,color=GRAY)
ax.set_xlabel(r'Boundary multiplier $\beta$'); ax.set_ylabel(r'Upper-window $W_{b}$'); ax.set_ylim(0,1.03); ax.legend(loc='lower right',bbox_to_anchor=(1.02,0.0),fontsize=7.5)
ax=axs[0,1]; tag(ax,'(b)')
for bb,(om,fb) in zip(b,D['flow']):
    o=np.argsort(fb); sc=ax.scatter(np.full(len(om),bb),np.array(om)[o],c=np.array(fb)[o],cmap=cm,vmin=0,vmax=1,s=2.2,linewidths=0,rasterized=True)
ax.plot(b,0.0336*np.sqrt(b),color=INK,lw=0.8,ls='--'); ax.text(2.15,0.0336*np.sqrt(2.15)+0.0022,r'$\propto\sqrt{\beta}$',fontsize=9,rotation=24)
ax.set_xlabel(r'Boundary multiplier $\beta$'); ax.set_ylabel(r'Lifted frequencies $\Omega$'); ax.set_ylim(0,0.062)
cb=fig.colorbar(sc,ax=ax,pad=0.02,fraction=0.05); cb.set_label(r'$f_{b}$',rotation=0,labelpad=8); cb.outline.set_visible(False)
ax=axs[1,0]; tag(ax,'(c)')
for c,col,mk in (('vertex',TEAL,'o'),('face',RUST,'s')):
    s=D['sens'][c]; ax.scatter(np.array(s['fb'])/2,s['S'],s=13,c=col,marker=mk,alpha=0.75,linewidths=0,label=f"{c.capitalize()}, N = {181 if c=='vertex' else 315}")
ax.plot([0,0.5],[0,0.5],color=INK,lw=0.8,ls='--',zorder=0); ax.set_xlim(0,0.5); ax.set_ylim(0,0.5)
ax.set_xlabel(r'Energy prediction $\frac{1}{2}\langle f_{b}\rangle_{\mathcal{M}}$'); ax.set_ylabel(r'Finite difference $S^{\mathrm{FD}}_{\mathcal{M}}$'); ax.legend(loc='upper left')
ax=axs[1,1]; tag(ax,'(d)')
for c,col,mk in (('vertex',TEAL,'o'),('face',RUST,'s')):
    s=D['sens'][c]; ax.scatter(s['wb'],s['fb'],s=13,c=col,marker=mk,alpha=0.75,linewidths=0)
ax.annotate('soft rim modes:\nlarge motion, little\nenergy in rim angles',xy=(0.935,0.06),xytext=(0.27,0.1),fontsize=7.5,arrowprops=dict(arrowstyle='-',color=GRAY,lw=0.7),va='center')
ax.set_xlim(0,1.02); ax.set_ylim(0,1.02); ax.set_xlabel(r'Boundary weight $\langle W_{b}\rangle_{\mathcal{M}}$'); ax.set_ylabel(r'Energy fraction $\langle f_{b}\rangle_{\mathcal{M}}$')
fig.tight_layout(w_pad=2.0,h_pad=1.6); fig.savefig('out/fig3_boundary_tuning.png'); plt.close(fig)

# ---------------- Fig 4: Euclidean control
from matplotlib.ticker import NullFormatter, FixedLocator
def nticks(ax):
    ax.xaxis.set_major_locator(FixedLocator([200,500,1000,2000])); ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v,p:f'{int(v)}')); ax.xaxis.set_minor_formatter(NullFormatter())
H=[r for r in C5 if r['p']==7 and r['center']=='vertex']; E=sorted([r for r in C5 if r['p']==6],key=lambda r:r['N'])
fig,axs=plt.subplots(2,2,figsize=(6.5,5.3))
ax=axs[0,0]; tag(ax,'(a)',-0.2,1.03)
for R,col,mk,name in ((H,TEAL,'o','{7,3}'),(E,RUST,'s','{6,3}')):
    N=[r['N'] for r in R]
    Y={key:[r['sweep']['1.0'][key] for r in R] for key in ('om_min','om_top','om_next')}
    if name=='{7,3}':
        BB=json.load(open('big.json'))
        for L in ('6','7','8'):
            N.append(BB[L]['N'])
            for key in Y: Y[key].append(BB[L][key])
    for key,ls in (('om_min','-'),('om_top','--'),('om_next',':')): ax.loglog(N,Y[key],ls,color=col,marker=mk,ms=3.5,lw=1.3)
ax.set_xlabel('Sites $N$'); ax.set_ylabel(r'$\Omega$'); ax.set_ylim(3e-7,1.5); ax.set_xlim(130,150000); ax.xaxis.set_minor_formatter(NullFormatter())
ax.text(30000,0.21,r'$\Omega_{\mathrm{next}}$',color=TEAL,fontsize=8.5,va='center'); ax.text(3200,0.12,r'$\Omega_{\mathrm{next}}$',color=RUST,fontsize=8.5,va='center')
ax.text(30000,0.04,r'$\Omega_{\mathrm{top}}$',color=INK,fontsize=8.5,va='center'); ax.text(3200,0.0015,r'$\Omega_{\mathrm{min}}$',color=RUST,fontsize=8.5,va='center'); ax.text(30000,9e-7,r'$\Omega_{\mathrm{min}}$',color=TEAL,fontsize=8.5,va='center')
ax.legend(handles=[Line2D([],[],color=TEAL,marker='o',ms=4,label='{7,3}'),Line2D([],[],color=RUST,marker='s',ms=4,label='{6,3}')],loc='lower left',bbox_to_anchor=(0.0,0.02))
ax=axs[0,1]; tag(ax,'(b)',-0.2,1.03); bl=[0.5,1.0,1.25,1.5,2.0,3.0]
r=H[-1]; ax.plot(bl,[r['sweep'][str(x)]['up_bw'] for x in bl],'-',color=TEAL,marker='o',ms=4); ax.text(3.08,0.985,f"{{7,3}}, {r['N']}",color=TEAL,fontsize=8,va='center')
for r,al in zip([e for e in E if e['center']=='vertex'],(0.4,0.6,0.8,1.0)):
    y=[r['sweep'][str(x)]['up_bw'] for x in bl]; ax.plot(bl,y,'--',color=RUST,alpha=al,marker='s',ms=3.5,lw=1.3)
    if r['N']!=433: ax.text(3.08,y[-1],f"{{6,3}}, {'181, 433' if r['N']==181 else r['N']}",color=RUST,fontsize=8,va='center')
ax.set_xlim(0.4,4.05); ax.set_xticks([0.5,1,1.5,2,2.5,3]); ax.set_xlabel(r'Boundary multiplier $\beta$'); ax.set_ylabel(r'Upper-window $W_{b}$'); ax.set_ylim(0,1.05)
ax=axs[1,0]; tag(ax,'(c)',-0.2,1.03)
for R,col,mk,ls in ((H,TEAL,'o','-'),(E,RUST,'s','--')):
    N=[r['N'] for r in R]; ax.semilogx(N,[r['sweep']['2.0']['up_bw'] for r in R],ls,color=col,marker=mk,ms=4); ax.semilogx(N,[r['bfrac'] for r in R],':',color=col,marker=mk,ms=3,mfc='white',lw=1.1)
nticks(ax); ax.set_xlim(150,4200); ax.set_xlabel('Sites $N$'); ax.set_ylabel(r'Fraction'); ax.set_ylim(0,1.08)
ax.text(1500,1.0,r'$W_{b}$, $\beta=2$',color=TEAL,fontsize=8,va='center'); ax.text(1500,0.66,'site share',color=TEAL,fontsize=8,va='center')
ax.text(1800,0.5,r'$W_{b}$, $\beta=2$',color=RUST,fontsize=8,va='center'); ax.text(1500,0.19,'site share',color=RUST,fontsize=8,va='center')
ax=axs[1,1]; tag(ax,'(d)',-0.2,1.03)
for R,col,mk,ls in ((H,TEAL,'o','-'),(E,RUST,'s','--')):
    N=[r['N'] for r in R]; ax.loglog(N,[r['sweep']['1.0']['soft_bw'] for r in R],ls,color=col,marker=mk,ms=4); ax.loglog(N,[r['sweep']['1.0']['soft_fb'] for r in R],':',color=col,marker=mk,ms=3,mfc='white',lw=1.1)
nticks(ax); ax.set_xlim(150,4200); ax.set_xlabel('Sites $N$'); ax.set_ylabel('Softest pair'); ax.set_ylim(6e-4,2.2)
ax.text(1500,0.95,r'$W_{b}$',color=TEAL,fontsize=8.5,va='center'); ax.text(2900,0.1,r'$W_{b}$',color=RUST,fontsize=8.5,va='center')
ax.text(1500,0.00125,r'$f_{b}$',color=TEAL,fontsize=8.5,va='center'); ax.text(2900,0.0023,r'$f_{b}$',color=RUST,fontsize=8.5,va='center')
fig.tight_layout(w_pad=2.0,h_pad=1.6); fig.savefig('out/fig4_euclidean_control.png'); plt.close(fig)

# ---------------- Fig 6: interior edge and counts in {3,7}
et=np.array(T['etas']); fig,axs=plt.subplots(1,2,figsize=(6.5,2.85))
ax=axs[0]; tag(ax,'(a)',-0.2,1.03); f=T['fits']
ax.fill_between(et,[min(x.values()) for x in f],[max(x.values()) for x in f],color=TEAL,alpha=0.2,lw=0,label='Six-fit range')
ax.plot(et,[x['profile15'] for x in f],'-',color=TEAL,marker='o',ms=4,label=r'Profile weights, $n_{\max}=15$'); ax.axhline(0.795,color=GRAY,ls=':',lw=1,label=r'Central-force reference, 0.795')
ax.set_xlabel(r'$\eta$'); ax.set_ylabel(r'Interior-edge estimate $\widehat{\Omega}_{g}$'); ax.legend(loc='upper left')
ax=axs[1]; tag(ax,'(b)',-0.2,1.03)
for c,col,mk in (('vertex',TEAL,'o'),('face',RUST,'s')):
    r=T['counts'][c]['rows']; ax.fill_between(et,[x['lo'] for x in r],[x['hi'] for x in r],color=col,alpha=0.15,lw=0)
    ax.plot(et,[x['fit'] for x in r],'-',color=col,marker=mk,ms=4,label=f"{c.capitalize()}, below fitted edge"); ax.plot(et,[x['fixed'] for x in r],'--',color=col,marker=mk,ms=3,mfc='white',label=f"{c.capitalize()}, below 0.795")
ax.set_xlabel(r'$\eta$'); ax.set_ylabel(r'Fraction of modes $C_{N}$'); ax.set_ylim(0.105,0.21); ax.legend(loc='upper left',fontsize=7.5)
fig.tight_layout(w_pad=2.0); fig.savefig('out/fig6_edge_counts.png'); plt.close(fig); print('ok')
