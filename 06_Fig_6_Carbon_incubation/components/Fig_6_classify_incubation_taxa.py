# Fig 6 | Classify taxa and estimate species-level support from the incubation catalog.
from pathlib import Path
import pandas as pd
import numpy as np
import json, hashlib

OUT=Path(__file__).resolve().parents[1]; D=OUT/'data'; SRC=OUT.parent/'2 宏基因组计算数据'
samples=[f'{g}-28-{r}' for g in 'ABCDEF' for r in (1,2,3) if (g,r)!=('F',1)]+[f'Origin-{r}' for r in (1,2,3)]
guilds=['Archaea','Bacteria','Fungi','Algae','Protists','Invertebrates']
def classify(r):
 k,p,c=r.Kingdom,r.Phylum,r.Class
 if k in ['Archaea','Bacteria']:return k
 if k=='Viruses':return 'Viruses'
 if k!='Eukaryota':return 'Unassigned'
 if p in ['Ascomycota','Basidiomycota','Microsporidia','Chytridiomycota','Mucoromycota','Zoopagomycota','Blastocladiomycota']:return 'Fungi'
 # Algae is an operational taxonomic group, not an assertion of phototrophy.
 if p in ['Chlorophyta','Rhodophyta','Bacillariophyta','Haptophyta','Cryptophyta','Glaucophyta'] or c in ['Cryptophyceae','Chlorarachniophyceae','Euglenophyceae']:return 'Algae'
 if p in ['Ciliophora','Apicomplexa','Amoebozoa','Evosea','Cercozoa','Euglenozoa']:return 'Protists'
 if p in ['Arthropoda','Rotifera','Annelida','Mollusca','Nematoda','Platyhelminthes','Cnidaria','Porifera','Tardigrada','Bryozoa','Nemertea','Echinodermata','Gastrotricha']:return 'Invertebrates'
 if p=='Streptophyta':return 'Land_plants_or_unresolved_Streptophyta'
 if p=='Chordata':return 'Chordates'
 return 'Other_Eukaryota'

print('Reading gene taxonomy',flush=True)
tax=pd.read_csv(SRC/'NR/nucleotide.tax',sep='\t',dtype=str).fillna('Unassigned')
assert not tax.Name.duplicated().any()
lineage=tax.drop(columns=['Name','taxid']).drop_duplicates()
lineage['Guild']=lineage.apply(classify,axis=1)
raw=pd.read_csv(SRC/'NR/tax.Species.raw.txt',sep='\t',index_col=0)[samples]
assert not raw.index.duplicated().any() and np.isfinite(raw).all().all()
rows=[]
for sp,part in lineage.groupby('Species'):
 if sp not in raw.index:continue
 gs=part.Guild.unique();guild=gs[0] if len(gs)==1 else 'Conflicting_lineage'
 if sp=='Unassigned':guild='Unassigned'
 note='Taxonomic annotation; organism presence and activity not independently verified'
 if sp=='Cryptomonas paramecium':note='Nonphotosynthetic cryptophyte; retained in taxonomic Algae; not a producer proxy'
 if (part.Phylum=='Apicomplexa').any() or (part.Order=='Trypanosomatida').any():note='Parasitic-lineage annotation; not a bacterivorous-consumer proxy'
 rows.append(dict(Species=sp,Guild=guild,Kingdom=';'.join(sorted(part.Kingdom.unique())),Phylum=';'.join(sorted(part.Phylum.unique())),Class=';'.join(sorted(part.Class.unique())),Genus=';'.join(sorted(part.Genus.unique())),n_lineages=len(part),Annotation_note=note))
meta=pd.DataFrame(rows).set_index('Species').reindex(raw.index)
assert meta.Guild.notna().all()
meta['n_annotated_genes']=tax.groupby('Species').size().reindex(meta.index,fill_value=0)
meta['n_retained_samples_detected']=(raw>0).sum(axis=1)
meta.to_csv(D/'Species_classification_audit.csv',index_label='Species')
lineage[lineage.Species.isin(raw.index)].to_csv(D/'Species_lineage_records.csv',index=False)
raw.to_csv(D/'Species_abundance_all.csv',index_label='Species')
coverage=[]
for guild in guilds+sorted(set(meta.Guild)-set(guilds)):
 x=raw.loc[meta.Guild==guild]
 for s in samples:coverage.append(dict(sample=s,treatment='Origin' if s.startswith('Origin') else s[0],guild=guild,annotated_species=int((x[s]>0).sum()),abundance_fraction_of_species_table=float(x[s].sum()/raw[s].sum())))
pd.DataFrame(coverage).to_csv(D/'Guild_coverage.csv',index=False)

# Recover gene-level count support. This is an estimated gene read count,
# not an amplicon count or a cell count; no rarefaction is claimed.
print('Aggregating estimated gene read counts and detected-gene support',flush=True)
spmap=tax.set_index('Name').Species
counts=pd.DataFrame(0.,index=raw.index,columns=samples)
support=pd.DataFrame(0,index=raw.index,columns=samples)
matched=0
for chunk in pd.read_csv(SRC/'salmon/gene.count',sep='\t',usecols=['Name']+samples,chunksize=100000):
 sp=chunk.Name.map(spmap);ok=sp.isin(raw.index);matched+=int(ok.sum())
 z=chunk.loc[ok,samples];z.index=sp[ok]
 a=z.groupby(level=0).sum();b=(z>0).groupby(level=0).sum()
 counts.loc[a.index]+=a;support.loc[b.index]+=b
counts.to_csv(D/'Species_gene_counts.csv',index_label='Species')
support.to_csv(D/'Species_detected_gene_support.csv',index_label='Species')
print('Matched gene rows',matched,flush=True)
pd.DataFrame({'sample':samples,'treatment':['Origin' if s.startswith('Origin') else s[0] for s in samples],'n_DOM_same_treatment_time':[0 if s.startswith('Origin') else 1 for s in samples]}).to_csv(D/'Sample_manifest.csv',index=False)
manifest=[]
for rel in ['NR/nucleotide.tax','NR/tax.Species.raw.txt','salmon/gene.count']:
 f=SRC/rel;h=hashlib.sha256()
 with f.open('rb') as stream:
  for b in iter(lambda:stream.read(1024*1024),b''):h.update(b)
 manifest.append(dict(path=str(f),sha256=h.hexdigest()))
(OUT/'reproducibility/source_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False))
print(meta.groupby('Guild').size().to_string(),flush=True)
