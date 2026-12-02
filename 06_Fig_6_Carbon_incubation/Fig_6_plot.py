"""Fig. 6. CTAs, WTAs, carbon-processing KO diversity and substrate-level DOM changes."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "00_shared"))
from incubation_plots import INPUTS, plot_paths, read_models, regression_lines, use_arial

results, output = plot_paths(__doc__)
d = pd.read_csv(INPUTS / "incubation_bottles.csv")
r = read_models(results, ["Table_S31_Fig_6_ols.csv"])
lines = regression_lines(d, r)
dom=['Delta_RaoQ_HC','Delta_RaoQ_NC','Delta_RaoQ_AImod','Delta_RaoQ_NOSC'];labels=['H/C','N/C',r'AI$_{mod}$','NOSC']
classes=['Recalcitrant','Labile'];colors=['#E69F00','#009E73'];markers=['o','^']
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial'],
 'font.size':8,'axes.labelsize':8,'axes.linewidth':.7,'xtick.labelsize':7,'ytick.labelsize':7,
 'pdf.fonttype':42,'svg.fonttype':'none','mathtext.default':'regular','savefig.facecolor':'white'})
def strip(ax,title,letter,fs=8.3,fill="#DCE9F2"):
    w=ax.get_position().width*ax.figure.get_size_inches()[0];h=ax.get_position().height*ax.figure.get_size_inches()[1]
    sh=.19/h;gap=.025/h
    ax.add_patch(Rectangle((0,1+gap),1,sh,transform=ax.transAxes,facecolor=fill,edgecolor='#555',lw=.7,clip_on=False))
    ax.text(.5,1+gap+sh/2,title,transform=ax.transAxes,ha='center',va='center',fontsize=fs)
    ax.text(-.32/w,1+gap+sh/2,f'({letter})' if letter else '',transform=ax.transAxes,ha='left',va='center',fontsize=10,fontweight='bold')
def stat(p):return '<0.001' if p<.001 else f'={p:.3f}'
def scatter(ax,p,y,mini=False):
    for k,c in enumerate(classes):
        z=d[d.carbon_class==c];m=r[(r.predictor==p)&(r.response==y)&(r.carbon_class==c)].iloc[0]
        ax.scatter(z[p]/m.predictor_divisor,z[y],c=colors[k],marker=markers[k],s=16 if mini else 28,
                   edgecolors='white',linewidths=.45,zorder=3)
        l=lines[(lines.predictor==p)&(lines.response==y)&(lines.carbon_class==c)]
        ax.plot(l.x,l.y,color=colors[k],ls='--',lw=1.15)
        ax.text(.035,.96-k*.14,rf'$R^2$={m.R_squared:.2f}; $p${stat(m.P_OLS_nominal)}',
           transform=ax.transAxes,color=colors[k],va='top',fontsize=6.4 if mini else 7.4)
    lo,hi=d[y].min(),d[y].max();span=hi-lo
    ax.set_ylim(lo-.13*span,hi+.48*span);ax.margins(x=.11)
    if y in dom:ax.axhline(0,color='#BBB',lw=.65,ls=':',zorder=0)
    ax.xaxis.set_major_locator(MaxNLocator(3));ax.yaxis.set_major_locator(MaxNLocator(3 if mini else 4))
    ax.tick_params(length=2.8,width=.65,pad=2,labelsize=6.4 if mini else 7)
    ax.set_xlabel("Carbon-gene H′" if p=='Carbon_KO_Shannon' else p.split('_')[1]+' (×10³)',fontsize=6.8 if mini else 8,labelpad=3)
    ax.set_ylabel((r'ΔRaoQ' if mini else 'ΔRaoQ('+labels[dom.index(y)]+')') if y in dom else "Carbon-gene H′",fontsize=6.8 if mini else 8,labelpad=3)

use_arial()
fig=plt.figure(figsize=(10,8.7))
# Axis coordinates reproduce the user-edited PDF, expressed in PDF points.
xs=[54,231.115,408.229,585.344]
ys=[480.922,349.112,216.582,65.772]
def axes(x,y,w=123.856,h=85.97):
    return fig.add_axes([x/720,y/626.4,w/720,h/626.4])
for row in range(2):
    for col in range(4):
        network='CTAs' if col<2 else 'WTAs';idx=row*2+col%2
        letter=('a' if col==0 else 'b' if col==2 else '') if row==0 else ''
        ax=axes(xs[col],ys[row]);strip(ax,'RaoQ('+labels[idx]+')',letter,8,fill='#DCE9F2')
        scatter(ax,'Overall_'+network,dom[idx])
for col,network in enumerate(['CTAs','WTAs']):
    ax=axes(xs[col*2],ys[2],300.971,87.69)
    strip(ax,network+' and carbon-gene diversity','cd'[col],fill='#DDECE6')
    scatter(ax,'Overall_'+network,'Carbon_KO_Shannon')
for col,y in enumerate(dom):
    ax=axes(xs[col],ys[3]);strip(ax,'Carbon genes: '+labels[col],'e' if col==0 else '',8,fill='#F3E7CF')
    scatter(ax,'Carbon_KO_Shannon',y)
hh=[Line2D([0],[0],color=colors[i],marker=markers[i],ls='--',markersize=5.3,
    markeredgecolor='white',markeredgewidth=.4,label=l) for i,l in enumerate([
    'Relatively recalcitrant carbon (A–C)','Relatively labile carbon (D–F)'])]
fig.legend(handles=hh,loc='upper center',bbox_to_anchor=(.53,.965),ncol=2,frameon=False,fontsize=8.7)

for extension in ("pdf", "svg", "png"):
    fig.savefig(output / f"Fig_6.{extension}", bbox_inches="tight", pad_inches=0.05, dpi=450)
plt.close(fig)
