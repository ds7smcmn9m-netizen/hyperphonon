"""Regenerate the statistical sensitivity figure from the saved numeric tables."""
import csv
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import MaxNLocator,FormatStrFormatter

root=Path(__file__).resolve().parent/'fit-sensitivity'
s=json.loads((root/'summary.json').read_text())
c=json.loads((root/'compatibility.json').read_text())
a=c['calibrated']
with (root/'weight-scan.csv').open() as f:
    rows=[r for r in csv.DictReader(f) if r['interval']=='student' and r['exact_through']=='0']
p=sorted(set(float(r['p']) for r in rows))
alpha=sorted(set(float(r['alpha']) for r in rows))
z=np.empty((len(alpha),len(p)))
for r in rows:z[alpha.index(float(r['alpha'])),p.index(float(r['p']))]=float(r['omega'])
fig,axes=plt.subplots(1,2,figsize=(11.7,4.8),layout='constrained')
ax=axes[0]
im=ax.pcolormesh(p,alpha,z,shading='auto',cmap='viridis')
fig.colorbar(im,ax=ax,label='Fitted frequency gap ω')
ax.contour(p,alpha,z,levels=[a['omega']],colors='white',linewidths=1.2)
ax.scatter([a['p']],[a['alpha']],color='#d26b36',s=55,edgecolors='white',zorder=4)
ax.set(xlabel='Error-profile exponent β',ylabel='Moment-order exponent α',title='Same data and disclosed fit settings\nOnly the assumed error profile changes')
ax=axes[1]
labels=['Equal weights; residual Student-t','Relative errors; residual Student-t','Calibrated errors; absolute Gaussian']
vals=[s['baseline_equal'],s['baseline_relative'],a]
colors=['#17666b','#5e8591','#d26b36']
ax.axvspan(.791,.799,color='#8ba894',alpha=.18,label='Paper: 0.795 ± 0.004')
ax.axvline(.795,color='#657274',ls='--',lw=1)
for i,(v,color) in enumerate(zip(vals,colors)):
    ax.errorbar(v['omega'],2-i,xerr=v['omega_ci99_half'],fmt='o',color=color,capsize=4,ms=6)
ax.set_yticks([2,1,0],labels,fontsize=8)
ax.set(xlabel='Frequency gap ω (conditional 99% interval)',title='Matching the published interval requires\nan assumption about the error scale',ylim=(-.5,2.5))
ax.xaxis.set_major_locator(MaxNLocator(5))
ax.xaxis.set_major_formatter(FormatStrFormatter('%.3f'))
ax.grid(axis='x',alpha=.15)
ax.legend(loc='upper right',fontsize=8)
fig.savefig(root/'fit-sensitivity.png',dpi=300)
fig.savefig(root/'fit-sensitivity.pdf')
plt.close(fig)
