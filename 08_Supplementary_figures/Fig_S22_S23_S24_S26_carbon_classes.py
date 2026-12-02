"""Figs. S22–S24 and S26. Candidate-pool fractions, class diversity and whole-KO signals."""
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
d = pd.read_csv(INPUTS / "incubation_carbon_classes.csv")
r = read_models(results, ["Table_S33_carbon_class_ols.csv"])
curves = regression_lines(d, r, n_points=100)

families=d.Family.drop_duplicates().tolist()
pred=['Overall_CTAs','Positive_CTAs','Negative_CTAs','Overall_WTAs','Positive_WTAs','Negative_WTAs']
cl=['Recalcitrant','Labile'];colors=['#E69F00','#009E73'];markers=['o','^']
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],
 'font.size':8,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'axes.linewidth':.65,
 'pdf.fonttype':42,'svg.fonttype':'none','mathtext.default':'regular','savefig.facecolor':'white'})
use_arial()

def model(f,p,c,y):return r[(r.Family==f)&(r.predictor==p)&(r.carbon_class==c)&(r.response==y)].iloc[0]
def pf(p):return '<0.001' if p<.001 else f'={p:.3f}'
def strip(ax,title,letter,fs=8):
    wi=ax.get_position().width*ax.figure.get_size_inches()[0];he=ax.get_position().height*ax.figure.get_size_inches()[1]
    h=.18/he;gap=.025/he
    ax.add_patch(Rectangle((0,1+gap),1,h,transform=ax.transAxes,facecolor='#E8E8E8',edgecolor='#555',lw=.65,clip_on=False))
    ax.text(.5,1+gap+h/2,title,ha='center',va='center',transform=ax.transAxes,fontsize=fs)
    ax.text(-.31/wi,1+gap+h/2,f'({letter})',ha='left',va='center',transform=ax.transAxes,fontweight='bold',fontsize=10)
def save(fig,stem):
    for ext in ['png','pdf','svg']:fig.savefig(F/(stem+'.'+ext),dpi=450)
    plt.close(fig)
def overview(response,stem,response_text):
    fig,axs=plt.subplots(1,2,figsize=(10.7,4.55),gridspec_kw={'left':.18,'right':.985,'bottom':.30,'top':.86,'wspace':.13})
    for ci,ax in enumerate(axs):
        mat=np.array([[model(f,p,cl[ci],response).signed_R for p in pred] for f in families])
        im=ax.imshow(mat,cmap='RdBu_r',vmin=-1,vmax=1,aspect='auto')
        strip(ax,'Relatively '+('recalcitrant' if ci==0 else 'labile')+' carbon',string.ascii_lowercase[ci],9)
        ax.set_xticks(range(6),['Total\nCTAs','Positive\nCTAs','Negative\nCTAs','Total\nWTAs','Positive\nWTAs','Negative\nWTAs'],fontsize=7.4)
        ax.set_yticks(range(4),families if ci==0 else ['']*4,fontsize=8.2)
        ax.tick_params(length=0,pad=5)
        for i,f in enumerate(families):
            for j,p in enumerate(pred):
                m=model(f,p,cl[ci],response)
                ax.text(j,i,f'{m.R_squared:.2f}\np{pf(m.P_OLS_nominal)}',ha='center',va='center',fontsize=6.8,
                   color='white' if abs(m.signed_R)>.65 else '#222')
        ax.axvline(2.5,color='#333',lw=1)
        ax.set_xticks(np.arange(-.5,6,1),minor=True);ax.set_yticks(np.arange(-.5,4,1),minor=True)
        ax.grid(which='minor',color='white',lw=.6);ax.tick_params(which='minor',length=0)
    fig.text(.18,.964,response_text,fontsize=10,ha='left')
    ca=fig.add_axes([.43,.165,.35,.023]);cb=fig.colorbar(im,cax=ca,orientation='horizontal',ticks=[-1,-.5,0,.5,1])
    cb.ax.tick_params(labelsize=7,length=2);cb.set_label('Direction and strength of OLS association (r)',fontsize=8,labelpad=2)
    fig.text(.06,.055,'Cells: R² (top), nominal p (bottom). Paired biological samples: n = 9 / 8. Simple OLS; no covariates or p adjustment.',fontsize=7.7)
    fig.text(.06,.022,'Positive / negative denote network edge signs. Family KO sets are deduplicated within each class; no DOM response is used.',fontsize=7.7)
    save(fig,stem)

overview('Pool_relative_percent','Fig_S22','Carbon-processing gene classes: relative signal within the candidate KO pool')
overview('Within_family_Shannon','Fig_S23','Carbon-processing gene classes: within-class KO Shannon diversity')
overview('All_KO_relative_percent','Fig_S24','Carbon-processing gene classes: relative signal among all annotated KOs')

fig=plt.figure(figsize=(12.8,8.7))
gs=fig.add_gridspec(4,6,left=.064,right=.99,bottom=.105,top=.91,hspace=.67,wspace=.47)
handles=[Line2D([0],[0],color=colors[i],marker=markers[i],ls='--',lw=1.1,markersize=5,
    markeredgecolor='white',markeredgewidth=.4,label=label) for i,label in enumerate(['Relatively recalcitrant carbon (A–C)','Relatively labile carbon (D–F)'])]
fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.52,.995),ncol=2,frameon=False,fontsize=10)
fig.text(.26,.945,'Cross-trophic associations (CTAs)',ha='center',fontsize=10)
fig.text(.745,.945,'Within-trophic associations (WTAs)',ha='center',fontsize=10)
for i,f in enumerate(families):
    all_y=d.loc[d.Family==f,'Pool_relative_percent'];lo,hi=all_y.min(),all_y.max();span=hi-lo
    for j,p in enumerate(pred):
        ax=fig.add_subplot(gs[i,j]);strip(ax,p.replace('Overall_','Total ').replace('_',' '),string.ascii_lowercase[i*6+j],7.8)
        for ci,c in enumerate(cl):
            z=d[(d.Family==f)&(d.carbon_class==c)];m=model(f,p,c,'Pool_relative_percent')
            ax.scatter(z[p]/1000,z.Pool_relative_percent,c=colors[ci],marker=markers[ci],s=20,edgecolors='white',linewidths=.4,zorder=3)
            line=curves[(curves.Family==f)&(curves.predictor==p)&(curves.carbon_class==c)&(curves.response=='Pool_relative_percent')]
            ax.plot(line.x,line.y,color=colors[ci],lw=1.05,ls='--')
            ax.text(.035,.95-ci*.14,rf'$R^2$={m.R_squared:.2f}; $p${pf(m.P_OLS_nominal)}',color=colors[ci],transform=ax.transAxes,va='top',fontsize=6.8)
        ax.set_ylim(lo-.12*span,hi+.48*span);ax.margins(x=.1)
        ax.set_ylabel(f+'\nKO signal (%)' if j in [0,3] else 'KO signal (%)',fontsize=7.4,labelpad=2)
        ax.set_xlabel('Edges (×10³)',fontsize=7.5,labelpad=2)
        ax.xaxis.set_major_locator(MaxNLocator(3));ax.yaxis.set_major_locator(MaxNLocator(3))
        ax.tick_params(length=2.5,width=.65,pad=2,labelsize=6.8)
fig.text(.064,.053,'Rows: sugar, aromatic, N-containing and lipid carbon. KO signal (%) = unique family-KO signal / candidate-pool KO signal × 100.',fontsize=8)
fig.text(.064,.03,'All biological replicates retained (n = 9 / 8); simple OLS with nominal p. Five KOs overlap between N-containing and lipid classes.',fontsize=8)
save(fig,'Fig_S26')
print('Exported four figures as PDF, SVG and 450-dpi PNG.')
