# Tables S59 S60 | Pair KO signals with networks and DOM, including the six-treatment screens.
"""Exploratory treatment-level links: network -> carbon genes -> DOM.

All 16 existing carbon module definitions and all six DOM outcomes are retained.
No module or network variable is selected by its observed significance.
"""
from pathlib import Path
import re, itertools, json, hashlib
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parents[1];BASE=OUT.parents[1]
INC=BASE/'wenlin/多营养级三层面分析_2026-10-27'
SRC=BASE/'wenlin/2 宏基因组计算数据'
D=OUT/'data/incubation_carbon';D.mkdir(exist_ok=True)
groups=list('ABCDEF')
ss=[f'{g}-28-{i}' for g in groups for i in [1,2,3] if (g,i)!=('F',1)]
origin=[f'Origin-{i}' for i in [1,2,3]]
dom=pd.read_csv(OUT/'data/incubation/DOM_changes.csv')
defs=pd.read_csv(OUT/'data/04_function_definitions.csv')
modules=defs.Module.tolist()
kos={r.Module:sorted(set(re.findall(r'K\d{5}',r.Definition))) for _,r in defs.iterrows()}
pool=sorted(set().union(*map(set,kos.values())))
ko=pd.read_csv(SRC/'eggnog/eggnog.KEGG_ko.raw.txt',sep='\t',index_col=0)[ss+origin]
assert not ko.index.duplicated().any()
assert np.isfinite(ko.to_numpy()).all() and (ko.to_numpy()>=0).all()
assert len(pool)==125
valid=ko.index.str.fullmatch(r'K\d{5}')
all_total=ko.loc[valid].sum()
pool_total=ko.reindex(pool,fill_value=0).sum()
assert (all_total>0).all() and (pool_total>0).all()
records=[];audit=[]
for _,r in defs.iterrows():
    matched=[k for k in kos[r.Module] if k in ko.index]
    abundance=ko.reindex(kos[r.Module],fill_value=0).sum()
    audit.append(dict(Module=r.Module,Label=r.Label,Family=r.Family,Definition=r.Definition,
                      n_definition_KOs=len(kos[r.Module]),n_available_KOs=len(matched),
                      Matched_KOs=';'.join(matched),Missing_KOs=';'.join(k for k in kos[r.Module] if k not in matched)))
    for s in ss+origin:
        for norm,total in [('selected_125_KOs',pool_total),('all_annotated_KOs',all_total)]:
            records.append(dict(sample=s,treatment='Origin' if s in origin else s[0],Module=r.Module,
              Label=r.Label,normalization=norm,KO_signal=float(abundance[s]),
              Denominator=float(total[s]),Relative_signal=float(abundance[s]/total[s])))
fa=pd.DataFrame(records);fa.to_csv(D/'Carbon_module_sample_signals.csv',index=False)
pd.DataFrame(audit).to_csv(D/'Carbon_module_definition_audit.csv',index=False)
ft=fa.groupby(['normalization','treatment','Module','Label'],sort=False).agg(
    Mean=('Relative_signal','mean'),SD=('Relative_signal','std'),n=('Relative_signal','size')).reset_index()
ft.to_csv(D/'Carbon_module_treatment_signals.csv',index=False)
net=pd.read_csv(INC/'data/Network_sample_metrics.csv')
# Recover possible cross-group pairs from the existing total cross-group density.
net['Positive_CTA_density']=net.CTA_density*net.Positive_CTAs/net.Overall_CTAs
assert np.isfinite(net.Positive_CTA_density).all()
primary=['Node_num','Edge_num','AvgK','AvgCC','Graph_density','betweenness_centralization','degree_centralization','Modularity','Overall_WTAs','Negative_WTAs','Positive_WTAs','Overall_CTAs','Negative_CTAs','Positive_CTAs','CTA_density','Positive_CTA_density']
net.to_csv(D/'Network_sample_metrics_extended.csv',index=False)
nt=net[net.treatment.isin(groups)].groupby(['policy','variant','treatment'])[primary].mean().reset_index()
nt.to_csv(D/'Network_treatment_metrics_extended.csv',index=False)
perms=np.array(list(itertools.permutations(range(6))))
def rank_z(x):
    r=pd.Series(x).rank().to_numpy(dtype=float);r-=r.mean()
    n=np.linalg.norm(r)
    return r/n if n>0 else np.full(6,np.nan)
def corr(x,y):
    x=rank_z(x);y=rank_z(y)
    if not(np.isfinite(x).all() and np.isfinite(y).all()):return np.nan,np.nan
    r=float(x@y);null=y[perms]@x
    return r,float(np.mean(abs(null)>=abs(r)-1e-10))
def bh(p):
    p=np.asarray(p,dtype=float);n=len(p);valid=np.flatnonzero(np.isfinite(p));order=valid[np.argsort(p[valid])]
    out=np.full(n,np.nan)
    if len(order):out[order]=np.minimum.accumulate((p[order]*n/np.arange(1,len(order)+1))[::-1])[::-1].clip(0,1)
    return out
responses=['n_formulas','shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC']
rows=[]
for (policy,variant),nn in nt.groupby(['policy','variant']):
    nn=nn.set_index('treatment').loc[groups]
    for filt in ['as_provided','thesis_screen']:
        dd=dom[dom['filter']==filt].pivot(index='group',columns='metric',values='delta').loc[groups]
        for pred in primary:
            for response in responses:
                r,p=corr(nn[pred],dd[response]);rows.append(dict(Family='Network_DOM',policy=policy,variant=variant,filter=filt,Predictor=pred,Response=response,n=6,rho=r,p=p))
nd=pd.DataFrame(rows)
nd['q']=nd.groupby(['policy','variant','filter'],sort=False).p.transform(lambda x:bh(x.to_numpy()))
nd.to_csv(D/'Network_DOM_96_test_family.csv',index=False)
rows=[]
for norm,ff in ft[ft.treatment.isin(groups)].groupby('normalization'):
    ff=ff.pivot(index='treatment',columns='Module',values='Mean').loc[groups]
    for (policy,variant),nn in nt.groupby(['policy','variant']):
        nn=nn.set_index('treatment').loc[groups]
        for pred in primary:
            for module in modules:
                r,p=corr(nn[pred],ff[module]);rows.append(dict(Family='Network_function',normalization=norm,policy=policy,variant=variant,Predictor=pred,Response=module,n=6,rho=r,p=p))
nf=pd.DataFrame(rows)
nf['q']=nf.groupby(['normalization','policy','variant'],sort=False).p.transform(lambda x:bh(x.to_numpy()))
nf.to_csv(D/'Network_carbon_gene_associations.csv',index=False)
rows=[]
for norm,ff in ft[ft.treatment.isin(groups)].groupby('normalization'):
    ff=ff.pivot(index='treatment',columns='Module',values='Mean').loc[groups]
    for filt in ['as_provided','thesis_screen']:
        dd=dom[dom['filter']==filt].pivot(index='group',columns='metric',values='delta').loc[groups]
        for module in modules:
            for response in responses:
                r,p=corr(ff[module],dd[response]);rows.append(dict(Family='Function_DOM',normalization=norm,filter=filt,Predictor=module,Response=response,n=6,rho=r,p=p))
fd=pd.DataFrame(rows)
fd['q']=fd.groupby(['normalization','filter'],sort=False).p.transform(lambda x:bh(x.to_numpy()))
fd.to_csv(D/'Carbon_gene_DOM_associations.csv',index=False)
summary=[]
for label,df,keys in [
 ('Network_DOM',nd,['policy','variant','filter']),
 ('Network_function',nf,['normalization','policy','variant']),
 ('Function_DOM',fd,['normalization','filter'])]:
    for key,g in df.groupby(keys):
        summary.append(dict(Family=label,Specification=';'.join(map(str,key)),Tests=len(g),Min_p=float(g.p.min()),Min_q=float(g.q.min()),Positive_q05=int(((g.q<.05)&(g.rho>0)).sum()),Negative_q05=int(((g.q<.05)&(g.rho<0)).sum())))
pd.DataFrame(summary).to_csv(D/'Association_family_summary.csv',index=False)
manifest=[]
for p in [SRC/'eggnog/eggnog.KEGG_ko.raw.txt',OUT/'data/04_function_definitions.csv',INC/'data/Network_sample_metrics.csv',OUT/'data/incubation/DOM_changes.csv']:
    manifest.append(dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
(OUT/'reproducibility/incubation_carbon_source_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
print('Module definition pool:',len(pool),'KOs;',sum(k in ko.index for k in pool),'present in delivered KO table')
print(pd.DataFrame(summary).to_string(index=False))
print('Primary module signals: KO-level sums; not gene-deduplicated pathway abundance or pathway completeness.')
