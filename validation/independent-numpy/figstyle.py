import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
TEAL='#15616d'; RUST='#b85a30'; GRAY='#7d8a8c'; INK='#18282b'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.8,
 'axes.labelsize':10,'legend.frameon':False,'legend.fontsize':8,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'savefig.dpi':400,'lines.linewidth':1.6,'axes.edgecolor':INK,'text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK})
def tag(ax,s,x=-0.16,y=1.04): ax.text(x,y,s,transform=ax.transAxes,fontweight='bold',fontsize=11,va='bottom')
