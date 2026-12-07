"""Plot certified interval widths and function call accounting from exact records."""
import csv
from fractions import Fraction as Q
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

root=Path(__file__).resolve().parents[1]
data=json.loads((root/'records/certificates.json').read_text())
out=root/'figures';out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
blue='#205C82';rust='#B35329'
def f(q):return float(Q(q))
fig,axs=plt.subplots(1,2,figsize=(8.5,2.75),constrained_layout=True)
for ax,name,subtitle in zip(axs,('first','lehmer'),('First zeta gap','Classical Lehmer pair')):
    offset=7005 if name=='lehmer' else 0
    for row in [c for c in data if c['dataset']==name]:
        cs=row['cells'];x=[f(c['a'])-offset for c in cs]+[f(cs[-1]['b'])-offset]
        ys=[f(c['radius']) for c in cs]
        color,style=(rust,'--') if row['method']=='midpoint' else (blue,'-')
        ax.stairs(ys,x,baseline=None,color=color,ls=style,linewidth=1.5,label=row['method'].capitalize())
    width = row['target_width']
    ax.axhline(f(width), color='#404647', lw=1, ls=':',
               label=f"Target half-width {width}")
    ax.set_yscale('log')
    ax.set_title(subtitle, loc='left', y=1.16, fontweight='bold')
    ax.set_xlabel('Height t' if not offset else 'Height t − 7005')
    ax.set_ylabel('Certified half-width')
    ax.grid(True, axis='y', alpha=.17)
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.legend(loc='lower center', bbox_to_anchor=(.5, 1.015), ncol=3,
              fontsize=7, frameon=False, handlelength=1.45, columnspacing=.8)
fig.savefig(out/'widths.pdf',bbox_inches='tight');fig.savefig(out/'widths.png',dpi=180,bbox_inches='tight');plt.close(fig)
rows=list(csv.DictReader((root/'records/metrics.csv').open()))
fig,axs=plt.subplots(1,2,figsize=(8.5,2.05),constrained_layout=True)
for ax,name in zip(axs,('first','lehmer')):
    rows2=[r for r in rows if r['dataset']==name]
    for y,row in enumerate(rows2):
        val=int(row['value_calls']);der=int(row['derivative_calls'])
        ax.barh(y,val,color=blue,height=.48,label='Value' if y==0 else None)
        ax.barh(y,der,left=val,color=rust,height=.48,label='Derivative' if y==0 else None)
        ax.text(val+der+.02*max(int(v['total_calls']) for v in rows2),y,str(val+der),va='center')
    ax.set_xlim(0,max(int(v['total_calls']) for v in rows2)*1.19);ax.set_yticks([0,1],['Midpoint','Chord']);ax.invert_yaxis()
    ax.set_title('First zeta gap' if name=='first' else 'Classical Lehmer pair',loc='left',fontweight='bold');ax.set_xlabel('Distinct scalar evaluations');ax.xaxis.set_major_locator(MaxNLocator(5, integer=True));ax.legend(frameon=False,ncol=2,fontsize=7,loc='lower right')
fig.savefig(out/'calls.pdf',bbox_inches='tight');fig.savefig(out/'calls.png',dpi=180,bbox_inches='tight')
