# Fig S22 S23 S24 S26 | Calculate KO diversity, candidate-pool and whole-KO carbon-class fractions.
from pathlib import Path
import re,hashlib
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parents[1];D=O/'data';P=O.parents[2];BASE=P.parents[1]
defs=pd.read_csv(P/'data/04_function_definitions.csv')
obs=pd.read_csv(O.parent/'data/01_plot_data.csv')
samples=obs['sample'].tolist()
rawpath=BASE/'wenlin/2 宏基因组计算数据/eggnog/eggnog.KEGG_ko.raw.txt'
ko=pd.read_csv(rawpath,sep='\t',index_col=0)[samples]
assert len(samples)==17 and 'F-28-1' not in samples and not ko.index.duplicated().any()
assert np.isfinite(ko.to_numpy()).all() and (ko.to_numpy()>=0).all()
families=defs.Family.drop_duplicates().tolist()
assert families==['Sugar carbon','Aromatic carbon','N-containing carbon','Lipid carbon']
sets={f:set(re.findall(r'K\d{5}',' '.join(defs.loc[defs.Family==f,'Definition']))) for f in families}
pool=sorted(set.union(*sets.values()));assert len(pool)==125
pool_total=ko.reindex(pool,fill_value=0).sum()
all_total=ko.loc[ko.index.str.fullmatch(r'K\d{5}')].sum()
assert (pool_total>0).all() and (all_total>0).all()
rows=[];audit=[];members=[]
for f,ks in sets.items():
    x=ko.reindex(sorted(ks),fill_value=0)
    total=x.sum();prob=x.div(total)
    H=-(prob*np.log(prob.where(prob>0,1))).sum()
    assert (total>0).all()
    audit.append(dict(Family=f,Modules=';'.join(defs.loc[defs.Family==f,'Module']),
      Candidate_KOs=len(ks),Available_KOs=sum(k in ko.index for k in ks),
      Detected_KOs=int((x>0).any(axis=1).sum()),Missing_KOs=';'.join(sorted(ks-set(ko.index))),
      Shared_with_other_families=';'.join(sorted(k for k in ks if sum(k in ss for ss in sets.values())>1))))
    for k in sorted(ks):
        members.append(dict(Family=f,KO=k,Present_in_source=k in ko.index,
           Number_of_families=sum(k in ss for ss in sets.values()),
           Modules=';'.join(r.Module for r in defs.itertuples() if r.Family==f and k in re.findall(r'K\d{5}',r.Definition))))
    for s in samples:
        rows.append(dict(sample=s,treatment=s[0],carbon_class='Recalcitrant' if s[0] in 'ABC' else 'Labile',
           Family=f,KO_signal=total[s],Pool_denominator=pool_total[s],All_KO_denominator=all_total[s],
           Pool_relative_percent=100*total[s]/pool_total[s],All_KO_relative_percent=100*total[s]/all_total[s],
           Within_family_Shannon=H[s],Detected_KO_richness=int((x[s]>0).sum())))
signals=pd.DataFrame(rows)
netcols=['sample']+[f'{a}_{b}' for b in ['CTAs','WTAs'] for a in ['Overall','Positive','Negative']]
merged=signals.merge(obs[netcols],on='sample',validate='many_to_one')
merged.to_csv(D/'01_family_sample_signals.csv',index=False)
pd.DataFrame(audit).to_csv(D/'02_family_definition_audit.csv',index=False)
pd.DataFrame(members).to_csv(D/'03_family_KO_membership.csv',index=False)
overlap=pd.DataFrame([[len(sets[a]&sets[b]) for b in families] for a in families],index=families,columns=families)
overlap.index.name='Family';overlap.to_csv(D/'04_family_KO_overlap.csv')
defs.to_csv(D/'05_original_module_definitions.csv',index=False)
manifest=[]
for p in [rawpath,P/'data/04_function_definitions.csv',O.parent/'data/01_plot_data.csv']:
    manifest.append(dict(Source=str(p),SHA256=hashlib.sha256(p.read_bytes()).hexdigest()))
pd.DataFrame(manifest).to_csv(D/'06_source_manifest.csv',index=False)
assert len(merged)==68 and not merged.isna().any().any()
print(pd.DataFrame(audit)[['Family','Candidate_KOs','Available_KOs','Detected_KOs']].to_string(index=False))
print('Cross-family KO overlap:');print(overlap.to_string())
