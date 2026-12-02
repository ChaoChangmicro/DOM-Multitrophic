# Fig 6 | Assign substrate class and align bottle and substrate observations.
from pathlib import Path
import re,hashlib,json,shutil
import numpy as np
import pandas as pd
OUT=Path(__file__).resolve().parents[1];PARENT=OUT.parent;BASE=PARENT.parents[1];D=OUT/'data'
SRC=BASE/'wenlin/2 宏基因组计算数据'
defs=pd.read_csv(PARENT/'data/04_function_definitions.csv')
pool=sorted(set(re.findall(r'K\d{5}',' '.join(defs.Definition))))
assert len(pool)==125
samples=[f'{g}-28-{i}' for g in 'ABCDEF' for i in [1,2,3] if (g,i)!=('F',1)]
ko=pd.read_csv(SRC/'eggnog/eggnog.KEGG_ko.raw.txt',sep='\t',index_col=0)
x=ko.reindex(pool,fill_value=0)[samples]
p=x.div(x.sum(axis=0));H=-(p*np.log(p.where(p>0,1))).sum(axis=0)
gene=pd.DataFrame({'sample':samples,'treatment':[s[0] for s in samples],
 'carbon_class':['Recalcitrant' if s[0] in 'ABC' else 'Labile' for s in samples],
 'Carbon_KO_Shannon':H.reindex(samples).values,'Carbon_KO_Richness':(x>0).sum().reindex(samples).values,
 'Carbon_KO_total_signal':x.sum().reindex(samples).values})
gene.to_csv(D/'01_carbon_gene_diversity.csv',index=False)
pd.DataFrame({'KO':pool,'Present_in_source':[k in ko.index for k in pool],
 'Detected_in_retained_samples':(x>0).any(axis=1).values}).to_csv(D/'02_KO_pool_audit.csv',index=False)
net=pd.read_csv(PARENT/'data/incubation_carbon/Network_sample_metrics_extended.csv')
net=net[(net.policy=='as_annotated')&(net.variant=='paper_threshold')&net['sample'].isin(samples)]
master=gene.merge(net.drop(columns=['policy','variant','treatment']),on='sample',validate='one_to_one')
func=pd.read_csv(PARENT/'data/incubation_carbon/Carbon_module_sample_signals.csv')
func=func[(func.normalization=='selected_125_KOs')&func['sample'].isin(samples)].pivot(index='sample',columns='Module',values='Relative_signal')
master=master.merge(func,on='sample',validate='one_to_one');assert len(master)==17 and not master.isna().any().any()
master.to_csv(D/'03_sample_analysis_input.csv',index=False)
means=master.groupby(['treatment','carbon_class'],sort=True).mean(numeric_only=True).reset_index()
means['n_metagenomes']=means.treatment.map(master.treatment.value_counts());means['n_DOM_per_time']=1
delta=pd.read_csv(PARENT/'data/incubation/DOM_changes.csv')
dd=delta[delta['filter']=='as_provided'].pivot(index='group',columns='metric',values='delta').add_prefix('Delta_')
means=means.merge(dd,left_on='treatment',right_index=True,validate='one_to_one')
means.to_csv(D/'04_treatment_analysis_input.csv',index=False)
for nm in ['Carbon_module_definition_audit.csv']:
 shutil.copy2(PARENT/'data/incubation_carbon'/nm,D/nm)
groups=pd.DataFrame({'treatment':list('ABCDEF'),'Substrate':['Sodium lignosulfonate','Humic acid','Tannic acid','Polyglycerol fatty acid ester','Fish peptone','Sucrose'],
 'carbon_class':['Recalcitrant']*3+['Labile']*3,'n_metagenomes':[3,3,3,3,3,2],'n_DOM_initial':[1]*6,'n_DOM_endpoint':[1]*6})
groups.to_csv(D/'00_carbon_source_groups.csv',index=False)
manifest=[]
for path in [SRC/'eggnog/eggnog.KEGG_ko.raw.txt',PARENT/'data/04_function_definitions.csv',PARENT/'data/incubation/DOM_changes.csv',PARENT/'data/incubation_carbon/Network_sample_metrics_extended.csv',PARENT/'data/incubation_carbon/Carbon_module_sample_signals.csv']:
 manifest.append(dict(Path=str(path),SHA256=hashlib.sha256(path.read_bytes()).hexdigest()))
pd.DataFrame(manifest).to_csv(OUT/'code/source_manifest.csv',index=False)
design={'primary_predictor':'Overall_CTAs','primary_function':'Carbon_KO_Shannon',
 'primary_DOM':['Delta_RaoQ_HC','Delta_RaoQ_NC','Delta_RaoQ_AImod','Delta_RaoQ_NOSC'],
 'primary_family_tests':18,'primary_family_composition':'8 network-DOM + 2 treatment-adjusted network-gene diversity + 8 gene diversity-DOM',
 'role':'Exploratory reanalysis; definitions fixed before the new fits, not a preregistration',
 'network':'Existing common species-level mother network; all taxonomic groups kept separate',
 'functional_definition':'Natural-log Shannon diversity within the fixed 125 candidate KO set; not module completeness or expression'}
(OUT/'code/analysis_design.json').write_text(json.dumps(design,indent=2))
print('Prepared 17 paired network-gene samples and six independent treatment-level DOM contrasts.')
