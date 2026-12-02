"""Figs. S20, S21 and S25. Signed network links, shared DOM and sixteen functional modules."""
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
import string

results, F = plot_paths(__doc__)
data = pd.read_csv(INPUTS / "incubation_bottles.csv")
res = read_models(results, ["Table_S31_Fig_6_ols.csv", "Table_S32_signed_network_ols.csv", "Table_S34_module_ols.csv"])
curves = regression_lines(data, res)
definitions = pd.read_csv(INPUTS / "carbon_module_definitions.csv")
COL={'Recalcitrant':'#E69F00','Labile':'#009E73'}
MARK={'Recalcitrant':'o','Labile':'^'}
DOM=['Delta_RaoQ_HC','Delta_RaoQ_NC','Delta_RaoQ_AImod','Delta_RaoQ_NOSC']
TRAIT=['H/C','N/C',r'AI$_{mod}$','NOSC']
NET=['Overall_CTAs','Positive_CTAs','Negative_CTAs','Overall_WTAs','Positive_WTAs','Negative_WTAs']
SIGNED=['Positive_CTAs','Negative_CTAs','Positive_WTAs','Negative_WTAs']
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],
 'font.size':8,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,
 'axes.linewidth':.7,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
 'mathtext.default':'regular','savefig.facecolor':'white'})

use_arial()

def name(p):
    return p.replace('Overall_','Total ').replace('Positive_','Positive ').replace('Negative_','Negative ')
def result(p,y,c):
    return res[(res.predictor==p)&(res.response==y)&(res.carbon_class==c)].iloc[0]
def pf(p): return '<0.001' if p<.001 else f'={p:.3f}'
def strip(ax,title,letter,fs=8):
    height_inches=ax.get_position().height*ax.figure.get_size_inches()[1]
    height=.17/height_inches; gap=.025/height_inches; center=1+gap+height/2
    ax.add_patch(Rectangle((0,1+gap),1,height,transform=ax.transAxes,facecolor='#E8E8E8',edgecolor='#555',lw=.7,clip_on=False))
    ax.text(.5,center,title,transform=ax.transAxes,ha='center',va='center',fontsize=fs)
    width_inches=ax.get_position().width*ax.figure.get_size_inches()[0]
    ax.text(-.32/width_inches,center,f'({letter})',transform=ax.transAxes,ha='left',va='center',fontsize=10,fontweight='bold')
def legend(fig):
    h=[Line2D([0],[0],color=COL[c],ls='--',lw=1.1,marker=MARK[c],markersize=5.4,
        markeredgecolor='white',markeredgewidth=.4,label=label) for c,label in
        [('Recalcitrant','Relatively recalcitrant carbon (A–C)'),('Labile','Relatively labile carbon (D–F)')]]
    fig.legend(handles=h,loc='upper center',bbox_to_anchor=(.53,.998),ncol=2,frameon=False,fontsize=9,columnspacing=2)
def scatter(ax,p,y,letter,title=None):
    trait=TRAIT[DOM.index(y)] if y in DOM else None
    if title is None: title=name(p) if p!='Carbon_KO_Shannon' else 'Carbon genes: '+trait
    strip(ax,title,letter,7.8)
    all_y=[]
    for ci,c in enumerate(COL):
        z=data[data.carbon_class==c]; m=result(p,y,c)
        x=z[p]/m.predictor_divisor
        ax.scatter(x,z[y],c=COL[c],marker=MARK[c],s=21,edgecolors='white',linewidths=.4,zorder=3)
        line=curves[(curves.predictor==p)&(curves.response==y)&(curves.carbon_class==c)]
        ax.plot(line.x,line.y,color=COL[c],ls='--',lw=1.1,zorder=2)
        ax.text(.035,.955-ci*.135,rf'$R^2$={m.R_squared:.2f}; $p${pf(m.P_OLS_nominal)}',
            color=COL[c],transform=ax.transAxes,va='top',fontsize=7.1)
        all_y.extend(z[y].tolist())
    lo,hi=min(all_y),max(all_y); span=hi-lo or .1
    ax.set_ylim(lo-.12*span,hi+.43*span); ax.margins(x=.1)
    if y in DOM: ax.axhline(0,color='#BBB',ls=':',lw=.6,zorder=0)
    ax.set_ylabel(r'ΔRaoQ('+trait+')' if trait else "Carbon-gene H′",labelpad=3)
    ax.set_xlabel((name(p)+' (×10³)') if p!='Carbon_KO_Shannon' else "Carbon-gene H′",labelpad=3)
    ax.xaxis.set_major_locator(MaxNLocator(3)); ax.yaxis.set_major_locator(MaxNLocator(3))
    ax.tick_params(length=2.7,width=.65,pad=2)
def footer(fig,where=.024):
    fig.text(.073,where+.018,'Biological replicates: n = 9 / 8. Lines: simple OLS; p values are nominal and unadjusted.',fontsize=7.1)
    fig.text(.073,where,'DOM is shared within treatment (3 independent contrasts per carbon class); DOM p values are sensitivity calculations.',fontsize=7.1)
def save(fig,stem):
    for ext in ['pdf','svg','png']: fig.savefig(F/(stem+'.'+ext),dpi=450)
    plt.close(fig)

# 2. Network sign decomposition: paired gene measurements first; DOM overview below.
fig=plt.figure(figsize=(9.8,8.25)); legend(fig)
gs=fig.add_gridspec(3,6,left=.09,right=.985,bottom=.19,top=.922,hspace=.59,wspace=.75,height_ratios=[1,1,1.18])
for i,p in enumerate(NET):
    scatter(fig.add_subplot(gs[i//3,(i%3)*2:(i%3)*2+2]),p,'Carbon_KO_Shannon',string.ascii_lowercase[i])
for ci,c in enumerate(COL):
    ax=fig.add_subplot(gs[2,ci*3:ci*3+3])
    mat=np.array([[result(p,y,c).signed_R for y in DOM] for p in SIGNED])
    im=ax.imshow(mat,cmap='RdBu_r',vmin=-1,vmax=1,aspect='auto')
    strip(ax,'DOM associations: '+('recalcitrant' if ci==0 else 'labile'),string.ascii_lowercase[6+ci],8)
    ax.set_xticks(range(4),TRAIT,fontsize=8)
    ax.set_yticks(range(4),['+ CTAs','− CTAs','+ WTAs','− WTAs'],fontsize=7.8)
    ax.tick_params(length=0,pad=4)
    for i,p in enumerate(SIGNED):
        for j,y in enumerate(DOM):
            m=result(p,y,c)
            ax.text(j,i,f'{m.R_squared:.2f}\np{pf(m.P_OLS_nominal)}',ha='center',va='center',fontsize=6.7,
                color='white' if abs(m.signed_R)>.65 else '#222')
    ax.set_xticks(np.arange(-.5,4,1),minor=True);ax.set_yticks(np.arange(-.5,4,1),minor=True)
    ax.grid(which='minor',color='white',lw=.7);ax.tick_params(which='minor',length=0)
cbax=fig.add_axes([.36,.125,.38,.014]);cb=fig.colorbar(im,cax=cbax,orientation='horizontal',ticks=[-1,-.5,0,.5,1])
cb.ax.tick_params(labelsize=7,length=2);cb.set_label('Direction and strength of OLS association (r)',fontsize=7.5,labelpad=2)
fig.text(.09,.064,'Heatmap cells: R² (top) and nominal p (bottom). + / − denote positive / negative network edges.',fontsize=7.2)
fig.text(.09,.044,'Gene panels use paired biological observations (n = 9 / 8). DOM responses are shared within treatment;',fontsize=7.2)
fig.text(.09,.025,'DOM heatmap p values assume independent rows and are sensitivity calculations, not independent-DOM significance tests.',fontsize=7.2)
save(fig,'Fig_S20')

# 3. Every sign-specific DOM scatter, retained for transparent inspection.
fig=plt.figure(figsize=(9.8,8.15));legend(fig)
gs=fig.add_gridspec(4,4,left=.073,right=.985,bottom=.108,top=.922,hspace=.65,wspace=.43)
for i,p in enumerate(SIGNED):
    for j,y in enumerate(DOM):
        scatter(fig.add_subplot(gs[i,j]),p,y,string.ascii_lowercase[i*4+j],name(p)+': '+TRAIT[j])
footer(fig);save(fig,'Fig_S21')

# 4. All pre-existing carbon-processing modules; no selection by p value.
mods=definitions[definitions.Module.isin(data.columns)].drop_duplicates('Module')
assert len(mods)==16
fig,axs=plt.subplots(1,2,figsize=(10.2,7.0),gridspec_kw={'left':.265,'right':.98,'bottom':.22,'top':.94,'wspace':.11})
for ci,(ax,c) in enumerate(zip(axs,COL)):
    mat=np.array([[result(p,m,c).signed_R for p in NET] for m in mods.Module])
    im=ax.imshow(mat,cmap='RdBu_r',vmin=-1,vmax=1,aspect='auto')
    strip(ax,'Relatively '+('recalcitrant' if ci==0 else 'labile')+' carbon',string.ascii_lowercase[ci],9)
    ax.set_xticks(range(6),['Total\nCTAs','Positive\nCTAs','Negative\nCTAs','Total\nWTAs','Positive\nWTAs','Negative\nWTAs'],fontsize=7.1)
    ax.set_yticks(range(len(mods)),[f'{r.Module}  {r.Short}' for r in mods.itertuples()] if ci==0 else ['']*len(mods),fontsize=7.2)
    ax.tick_params(length=0,pad=4)
    for i,m in enumerate(mods.Module):
        for j,p in enumerate(NET):
            v=result(p,m,c).signed_R
            ax.text(j,i,f'{v:.2f}',ha='center',va='center',fontsize=6.4,color='white' if abs(v)>.65 else '#222')
    ax.axvline(2.5,color='#333',lw=1)
    ax.set_xticks(np.arange(-.5,6,1),minor=True);ax.set_yticks(np.arange(-.5,16,1),minor=True)
    ax.grid(which='minor',color='white',lw=.5);ax.tick_params(which='minor',length=0)
cbax=fig.add_axes([.40,.115,.42,.018]);cb=fig.colorbar(im,cax=cbax,orientation='horizontal',ticks=[-1,-.5,0,.5,1])
cb.set_label('Direction and strength of OLS association (r)',fontsize=8,labelpad=3)
fig.text(.08,.045,'All 16 existing carbon-processing modules; observed biological pairs, n = 9 / 8. No selection by significance.',fontsize=8)
fig.text(.08,.022,'Response: relative module signal within the fixed candidate KO pool; genomic potential, not expression or reaction rate.',fontsize=8)
save(fig,'Fig_S25')

