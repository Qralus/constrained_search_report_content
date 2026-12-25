"""Plot the empirical nRF distribution and the exact quartet match fraction."""
import csv, numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import PercentFormatter
from matplotlib.lines import Line2D
base=Path(__file__).resolve().parent
def read(path):
    with (base/path).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
genes=read('data/gene_rf.tsv')
quart=read('quartets/quartets.tsv')
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.unicode_minus':False,'axes.axisbelow':True,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False})
heading=FontProperties(family='DejaVu Sans',size=9.5,weight='bold')
cap=FontProperties(family='DejaVu Sans',size=9.5)
fig,axes=plt.subplots(1,2,figsize=(6.45,2.38),dpi=360)
fig.subplots_adjust(top=.84,left=.076,right=.98,bottom=.245,wspace=.31)
ns=[200,1000];nsz=[100000,300000,1000000];colors=['#205983','#B05120'];x=np.arange(3)
for j,n in enumerate(ns):
    rf=[[float(r['nRF']) for r in genes if int(r['Ne'])==z and int(r['n'])==n] for z in nsz]
    assert [len(r) for r in rf]==[1000]*3
    q=[next(float(r['Q']) for r in quart if int(r['Ne'])==z and int(r['n'])==n) for z in nsz]
    style={'color':colors[j],'linewidth':1}
    axes[0].boxplot(rf,positions=x+.13*(2*j-1),widths=.20,patch_artist=True,whis=(5,95),showfliers=False,boxprops=dict(edgecolor=colors[j],facecolor=colors[j]+'40'),medianprops=dict(color=colors[j],linewidth=1.4),capprops=style,whiskerprops=style)
    axes[1].plot(x,q,marker='os'[j],ms=5,lw=1.3,color=colors[j],mfc=colors[j] if not j else 'white',linestyle=['solid','dashed'][j])
for i,ax in enumerate(axes):
    ax.set_title(['A   Gene vs. species tree nRF','B   Quartet concordance'][i],fontproperties=heading,loc='left',pad=6)
    ax.set_xticks(x,labels=['100 K','300 K','1 M'])
    ax.tick_params(length=0,labelsize=9.5,pad=3)
    ax.set_xlim(-.42,2.42)
    ax.set_ylim(*[(.48,1.01),(.30,.83)][i])
    ax.set_yticks([np.arange(.5,1.01,.1),np.arange(.3,.81,.1)][i])
    if i:ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.grid(axis='y',color='#dbe1e6',linewidth=.6)
fig.legend([Line2D([0],[0],marker='o',color=colors[0],linewidth=1.4),Line2D([0],[0],marker='s',mfc='white',color=colors[1],linestyle='dashed',linewidth=1.4)],['200 taxa','1,000 taxa'],loc='lower center',ncol=2,prop=cap,frameon=False,bbox_to_anchor=(.5,-.018))
fig.savefig(base/'input.png',dpi=360,facecolor='white')
