import os
# Fig S3 S12 | Prepare DOC, compound classes and taxon compositions by size and season.
from pathlib import Path
import pandas as pd, numpy as np, json,hashlib
B=Path(os.environ["HANJIANG_PROJECT_ROOT"]);A=B/'分析过程';O=B/'论文撰写/结果补充整合_2026-10-17/核验'
env=pd.read_csv(A/'9层次分割和随机森林/glmmhp/env_bio_dom_new.csv').set_index('site')
env['Group']=env.Ecosystem.replace({'MSN':'MN','MLN':'MN'})
comp=A/'3营养级生物和DOM沿河道的堆积图'
dat=env[['season','Group','Network','TOC','Mol_Richness','Mol_Shannon','element_Shannon','compound_Shannon','RaoQ_C','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC']].copy()
rows=[]
for fn,kind in [('化合物合并.csv','compound'),('元素组成合并.csv','element')]:
 x=pd.read_csv(comp/'dom组成'/fn,index_col=0).loc[:,env.index]
 # The original stacked-plot script normalizes within the eight assigned classes.
 x=x.div(x.sum(axis=0),axis=1)*100
 for cat in x.index:
  dat[cat]=x.loc[cat]
  for season in ['Spring','Autumn']:
   v=x.loc[cat,env.index[env.season==season]]
   rows.append(dict(kind=kind,metric=cat,season=season,n=len(v),mean=v.mean(),sd=v.std(),median=v.median(),minimum=v.min(),maximum=v.max()))
pd.DataFrame(rows).to_csv(O/'Table_S14_DOM类别描述统计.csv',index=False)
dat.to_csv(O/'分组分析输入.csv')
br=[];missing={}
for name in ['archaea','bacteria','fungi','algae','protozoa','invertebrate']:
 for season in ['Spring','Autumn']:
  x=pd.read_csv(comp/f'生物组成/{name}_{season.lower()}.csv',index_col=0)
  samples=[c for c in x.columns if c in env.index and env.loc[c,'season']==season]
  missing[f'{name}_{season}']=[c for c in env.index[env.season==season] if c not in samples]
  x=x[samples]
  assert np.max(np.abs(x.sum()-1))<1e-6,(name,season)
  for tax,v in x.iterrows():
   br.append(dict(group=name,season=season,taxon=tax,n=len(samples),mean=v.mean()*100,sd=v.std()*100,median=v.median()*100))
pd.DataFrame(br).to_csv(O/'Table_S17_图示生物组成描述统计.csv',index=False)
(O/'样本及分类核查.json').write_text(json.dumps({'missing':missing,'group_counts':dat.groupby(['season','Group']).size().to_dict().__str__()},ensure_ascii=False,indent=2))
tr=A/'1沿河网的多样性/分子性质沿河网的模式/最新'
pd.read_csv(tr/'trait_others.csv').to_csv(O/'S13分析输入.csv',index=False)
print('group_counts',dat.groupby(['season','Group']).size().to_dict())
print('DOM means',pd.DataFrame(rows).pivot(index='metric',columns='season',values='mean').round(3).to_string())
br=pd.DataFrame(br)
for (g,s),v in br.groupby(['group','season']):print(g,s,v.nlargest(3,'mean')[['taxon','n','mean']].round(3).to_dict('records'))
print('missing',missing)
