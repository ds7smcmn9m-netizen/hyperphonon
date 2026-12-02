import sys; sys.path.insert(0, '.')
from figstyle import *; import numpy as np, cmath, math
import hpg
from hpg import Patch, mob
from matplotlib.patches import Arc, Circle
def geod(z,w,n=14):
    t=(w-z)/(1-z.conjugate()*w); return np.array([mob(z,s*t) for s in np.linspace(0,1,n)])
def draw(ax,p,q,L,c,title,ms):
    P=Patch(p,q,L,c)
    for i,j in P.edges:
        if P.flat: xs=np.array([P.z[i],P.z[j]])
        else: xs=geod(P.z[i],P.z[j])
        ax.plot(xs.real,xs.imag,color='#8fa9a6',lw=0.55,zorder=1)
    z=np.array(P.z); b=P.boundary
    ax.scatter(z[~b].real,z[~b].imag,s=ms,c=TEAL,marker='o',zorder=3,linewidths=0)
    ax.scatter(z[b].real,z[b].imag,s=ms,c=RUST,marker='s',zorder=3,linewidths=0)
    if not P.flat: ax.add_patch(Circle((0,0),1,fill=False,ec='#a3b9b4',lw=0.8)); ax.set_xlim(-1.03,1.03); ax.set_ylim(-1.03,1.03)
    else:
        r=abs(z).max()*1.04; ax.set_xlim(-r,r); ax.set_ylim(-r,r)
    ax.set_aspect('equal'); ax.axis('off'); ax.set_title(title,fontsize=9,pad=3,x=0.56)
    return P
fig,axs=plt.subplots(2,2,figsize=(6.5,6.6))
P=draw(axs[0,0],7,3,3,'vertex','{7,3}, three layers, 181 sites',7); tag(axs[0,0],'(a)',-0.02,0.98)
draw(axs[0,1],3,7,3,'vertex','{3,7}, three layers, 85 sites',9); tag(axs[0,1],'(b)',-0.02,0.98)
draw(axs[1,0],6,3,5,'vertex','{6,3} (Euclidean), five layers, 181 sites',7); tag(axs[1,0],'(c)',-0.02,0.98)
# (d) schematic of the two kinds of angular springs
ax=axs[1,1]; tag(ax,'(d)',-0.02,0.98); ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-1.9,2.75); ax.set_ylim(-2.5,1.9)
c0=0+0j; nb=[cmath.rect(1.25,math.radians(a)) for a in (200,80,320)]
c1=nb[2]; nb1=[c1+cmath.rect(1.25,math.radians(a)) for a in (20,)]
def zig(a,b,n=7,w=0.07):
    d=b-a; L=abs(d); u=d/L; v=1j*u; pts=[a,a+0.22*d]
    for k in range(n): pts.append(a+(0.22+0.56*(k+0.5)/n)*d+(w if k%2 else -w)*v)
    pts+= [a+0.78*d,b]; pts=np.array(pts); ax.plot(pts.real,pts.imag,color=INK,lw=0.9,zorder=2)
for w in nb: zig(c0,w)
zig(c1,nb1[0])
for a1,a2 in ((80,200),(200,320),(320,440)): ax.add_patch(Arc((0,0),0.7,0.7,theta1=a1+9,theta2=a2-9,color=TEAL,lw=2.2))
ax.add_patch(Arc((c1.real,c1.imag),0.62,0.62,theta1=29,theta2=131,color=RUST,lw=2.2,ls=(0,(3,1.2))))
ax.scatter([0,nb[0].real,nb[1].real],[0,nb[0].imag,nb[1].imag],s=46,c=TEAL,zorder=4)
ax.scatter([c1.real,nb1[0].real],[c1.imag,nb1[0].imag],s=46,c=RUST,marker='s',zorder=4)
ax.text(-0.25,0.62,r'$\eta k a^{2}$',color=TEAL,fontsize=10,ha='right'); ax.text(c1.real+0.12,c1.imag+0.5,r'$\beta\,\eta k a^{2}$',color=RUST,fontsize=10)
ax.text(nb[1].real*0.5+0.13,nb[1].imag*0.5,r'$k$',fontsize=10)
for k,(lab,col,mk) in enumerate((('interior site',TEAL,'o'),('outer-shell site',RUST,'s'))):
    ax.scatter([-1.1],[-1.25-0.3*k],s=30,c=col,marker=mk); ax.text(-0.9,-1.25-0.3*k,lab,va='center',fontsize=8.5)
ax.plot([-1.25,-0.97],[-1.85,-1.85],color=TEAL,lw=2.2); ax.text(-0.9,-1.85,'interior-centered angular spring',va='center',fontsize=8.5)
ax.plot([-1.25,-0.97],[-2.15,-2.15],color=RUST,lw=2.2,ls=(0,(3,1.2))); ax.text(-0.9,-2.15,'boundary-centered angular spring',va='center',fontsize=8.5)
ax.set_title('Bond and angular springs',fontsize=9,pad=3,x=0.56)
fig.subplots_adjust(left=0.02,right=0.98,top=0.96,bottom=0.02,wspace=0.06,hspace=0.1)
fig.savefig('out/fig1_lattices.png'); print('ok')
