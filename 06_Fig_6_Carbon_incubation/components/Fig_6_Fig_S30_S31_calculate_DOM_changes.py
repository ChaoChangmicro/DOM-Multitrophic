# Fig 6 Fig S30 S31 | Derive DOM diversity and changes from individual FT-ICR MS worksheets.
from pathlib import Path
import re,json,hashlib
import numpy as np
import pandas as pd
from types import SimpleNamespace
def braycurtis(a,b):
 a=np.asarray(a);b=np.asarray(b);return np.sum(abs(a-b))/np.sum(abs(a+b))
def spearmanr(a,b):return SimpleNamespace(statistic=float(np.corrcoef(pd.Series(a).rank(),pd.Series(b).rank())[0,1]))

OUT=Path(__file__).resolve().parents[1];SRC=OUT.parent/'2 宏基因组计算数据'
DATA=OUT/'data';DATA.mkdir(exist_ok=True)
groups=list('ABCDEF');samples=[f'{g}-28-{r}' for g in groups for r in (1,2,3) if (g,r)!=('F',1)]+[f'Origin-{r}' for r in (1,2,3)]
traits=['HC','NC','AImod','NOSC']
def entropy(p):
 p=np.asarray(p);p=p[p>0];return -np.sum(p*np.log(p))
def rao(x,p):
 idx=np.argsort(x);x=np.asarray(x)[idx];p=np.asarray(p)[idx]
 return float(2*np.sum(p*(x*(np.cumsum(p)-p)-(np.cumsum(p*x)-p*x))))
testx=np.array([0,1,3]);testp=np.array([.2,.3,.5]);assert np.isclose(rao(testx,testp),(abs(testx[:,None]-testx)*testp[:,None]*testp).sum())
def atomic(f):
 pairs=re.findall(r'([A-Z][a-z]?)(\d*)',str(f));assert ''.join(a+b for a,b in pairs)==f,f
 d={a:int(b or 1) for a,b in pairs};assert set(d)<=set('CHONSP'),f
 return [d.get(a,0) for a in 'CHONSP']
records=[];audit=[];formula_data={}
book=pd.ExcelFile(next(SRC.glob('*.xlsx')))
for sheet in book.sheet_names:
 d=pd.read_excel(book,sheet_name=sheet).iloc[:,:24];d=d[d.formula.notna()].copy()
 d['intens']=pd.to_numeric(d.intens,errors='coerce');assert np.isfinite(d.intens).all() and (d.intens>0).all()
 atoms=np.array([atomic(f) for f in d.formula]);C,H,O,N,S,P=atoms.T
 assert (C>0).all()
 for j,e in enumerate('CHONS'):
  assert np.allclose(d[e],atoms[:,list('CHONSP').index(e)]), (sheet,e)
 d['HC']=H/C;d['NC']=N/C;d['NOSC_calc']=(-H+3*N+2*O+2*S-5*P)/C
 den=C-.5*O-S-N-P
 with np.errstate(divide='ignore',invalid='ignore'):ai=(1+C-.5*O-S-.5*(H+N+P))/den
 ai=np.where(np.isfinite(ai)&(ai>=0),ai,0);d['AImod_calc']=ai
 audit.append(dict(sheet=sheet,raw_rows=len(d),unique_formulas=d.formula.nunique(),mz_below150=int((d['meas.m/z']<150).sum()),mz_above1000=int((d['meas.m/z']>1000).sum()),AI_negative_or_nonfinite_replaced=int(((~np.isfinite(pd.to_numeric(d.AI_mod,errors='coerce')))|(pd.to_numeric(d.AI_mod,errors='coerce')<0)).sum()),NOSC_max_abs_difference=float(np.max(abs(d.NOSC-d.NOSC_calc)))))
 masks={'as_provided':np.ones(len(d),bool),'thesis_screen':d['meas.m/z'].between(150,1000)&(d['S/N']>3)&(abs(d['err.ppm'])<=1)&d.C.between(1,50)&d.H.between(1,100)&d.O.between(1,30)&d.N.between(0,4)&d.S.between(0,2)}
 for filt,mask in masks.items():
  x=d.loc[mask].groupby('formula',sort=False).agg(intens=('intens','sum'),HC=('HC','first'),NC=('NC','first'),AImod=('AImod_calc','first'),NOSC=('NOSC_calc','first'))
  p=x.intens/x.intens.sum();g=sheet[0];time=28 if sheet.endswith('28') else 0
  rec=dict(sheet=sheet,group=g,day=time,filter=filt,n_formulas=len(x),shannon=entropy(p)/np.log(2))
  for t in traits:rec['RaoQ_'+t]=rao(x[t],p);rec['mean_'+t]=float(np.sum(p*x[t]))
  records.append(rec)
  if filt=='as_provided':formula_data[(g,time)]=x
dom=pd.DataFrame(records);dom.to_csv(DATA/'DOM_metrics.csv',index=False)
pd.DataFrame(audit).to_csv(DATA/'DOM_input_audit.csv',index=False)
deltas=[]
for filt in dom['filter'].unique():
 for g in groups:
  z=dom[(dom['filter']==filt)&(dom.group==g)].set_index('day')
  for t in ['n_formulas','shannon']+['RaoQ_'+t for t in traits]:
   a=float(z.loc[0,t]);b=float(z.loc[28,t]);deltas.append(dict(group=g,filter=filt,metric=t,initial=a,final=b,delta=b-a,percent_change=(b-a)/a*100 if a else np.nan))
delta=pd.DataFrame(deltas);delta.to_csv(DATA/'DOM_changes.csv',index=False)
mol=[]
for g in groups:
 a=formula_data[(g,0)];b=formula_data[(g,28)];common=a.index.intersection(b.index)
 mol.append(dict(group=g,initial_only=len(a.index.difference(b.index)),shared=len(common),endpoint_only=len(b.index.difference(a.index)),endpoint_only_intensity_fraction=float(b.loc[b.index.difference(a.index),'intens'].sum()/b.intens.sum())))
pd.DataFrame(mol).to_csv(DATA/'Formula_detection_turnover.csv',index=False)

def load(rel):
 d=pd.read_csv(SRC/rel,sep='\t',index_col=0);assert all(s in d for s in samples)
 d=d[samples].apply(pd.to_numeric);assert np.isfinite(d.to_numpy()).all() and (d.to_numpy()>=0).all()
 assert not d.index.duplicated().any();return d
tax=load('NR/tax.Genus.raw.txt');ko=load('eggnog/eggnog.KEGG_ko.raw.txt');cazy=load('eggnog/eggnog.CAZy.raw.txt')
tax=tax.drop(index='Unassigned',errors='ignore')
taxp=tax.div(tax.sum());kop=ko.div(ko.sum());cp=cazy.div(cazy.sum())
def grp(s):return 'Origin' if s.startswith('Origin') else s[0]
rows=[]
for s in samples:
 rows.append(dict(sample=s,group=grp(s),genus_richness=int((tax[s]>0).sum()),genus_shannon=entropy(taxp[s]),KO_richness=int((ko[s]>0).sum()),KO_shannon=entropy(kop[s]),CAZy_richness=int((cazy[s]>0).sum()),CAZy_shannon=entropy(cp[s])))
pd.DataFrame(rows).to_csv(DATA/'Metagenomic_metrics.csv',index=False)
def pcoa(p,label):
 arr=p.T.to_numpy();dist=np.array([[braycurtis(a,b) for b in arr] for a in arr]);n=len(dist);J=np.eye(n)-np.ones((n,n))/n
 eig,V=np.linalg.eigh(-.5*J@(dist**2)@J);idx=np.argsort(eig)[::-1];eig=eig[idx];V=V[:,idx]
 coords=V[:,:2]*np.sqrt(eig[:2]);pct=eig[:2]/eig[eig>0].sum()*100
 result=pd.DataFrame(coords,columns=['PCoA1','PCoA2']);result['sample']=samples;result['group']=[grp(s) for s in samples];result.to_csv(DATA/f'{label}_ordination.csv',index=False)
 return dict(axis1_percent=float(pct[0]),axis2_percent=float(pct[1]),negative_eigen_fraction=float(abs(eig[eig<0]).sum()/abs(eig).sum()))
ords={n:pcoa(p,n) for p,n in [(taxp,'Genus'),(kop,'KO')]}
classes=cazy.index.to_series().str.extract(r'^([A-Z]+)',expand=False)
classp=cp.groupby(classes.values).sum();classp.to_csv(DATA/'CAZy_class_fractions.csv',index_label='class')
classmeans=pd.DataFrame({g:classp[[s for s in samples if grp(s)==g]].mean(axis=1) for g in ['Origin']+groups})
assert (classmeans>0).all().all()
fc=np.log2(classmeans[groups].div(classmeans.Origin,axis=0));fc.to_csv(DATA/'CAZy_class_log2FC.csv',index_label='class')
centroids={n:pd.DataFrame({g:p[[s for s in samples if grp(s)==g]].mean(axis=1) for g in ['Origin']+groups}) for n,p in [('Genus',taxp),('KO',kop)]}
integr=[]
for g in groups:
 rec=dict(group=g,n_metagenomes=2 if g=='F' else 3,n_DOM_endpoint=1)
 for n,c in centroids.items():rec[n+'_Bray_to_Origin']=braycurtis(c[g],c.Origin)
 for t in traits:rec['delta_RaoQ_'+t]=float(delta[(delta['filter']=='as_provided')&(delta.group==g)&(delta.metric=='RaoQ_'+t)].delta.iloc[0])
 integr.append(rec)
integr=pd.DataFrame(integr);integr.to_csv(DATA/'Treatment_level_integration.csv',index=False)
assocs=[]
for pred in ['Genus_Bray_to_Origin','KO_Bray_to_Origin']:
 for t in traits:
  y='delta_RaoQ_'+t;rho=spearmanr(integr[pred],integr[y]).statistic
  loos=[spearmanr(integr.drop(i)[pred],integr.drop(i)[y]).statistic for i in integr.index]
  assocs.append(dict(predictor=pred,response=y,n_treatments=6,descriptive_rho=rho,leave_one_out_min=min(loos),leave_one_out_max=max(loos)))
pd.DataFrame(assocs).to_csv(DATA/'Exploratory_associations.csv',index=False)
manifest=[]
for s in list(pd.read_csv(SRC/'NR/tax.Genus.raw.txt',sep='\t',nrows=0).columns)[1:]:manifest.append(dict(sample=s,included=s in samples,reason='Included' if s in samples else 'Excluded by user',group=grp(s)))
pd.DataFrame(manifest).to_csv(DATA/'Sample_manifest.csv',index=False)
used=[next(SRC.glob('*.xlsx')),SRC/'NR/tax.Genus.raw.txt',SRC/'eggnog/eggnog.KEGG_ko.raw.txt',SRC/'eggnog/eggnog.CAZy.raw.txt']
(OUT/'reproducibility'/'source_manifest.json').write_text(json.dumps([dict(path=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in used],indent=2,ensure_ascii=False))
(DATA/'ordination_diagnostics.json').write_text(json.dumps(ords,indent=2))
print('DOM changes (%)');print(delta[delta['filter']=='as_provided'].pivot(index='group',columns='metric',values='percent_change').round(2).to_string())
print('Integration');print(integr.round(5).to_string(index=False));print('Associations');print(pd.DataFrame(assocs).round(3).to_string(index=False))
print('Sensitivity signs consistent',all(np.sign(delta[delta['filter']=='as_provided'].delta.values)==np.sign(delta[delta['filter']=='thesis_screen'].delta.values)))
print('Ordination',ords)
