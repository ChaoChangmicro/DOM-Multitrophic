import os
# Table S55 | Trace candidate KOs to the field nonredundant gene catalog.
from pathlib import Path
import csv,gzip,re,json
B=Path(os.environ["HANJIANG_PROJECT_ROOT"]);O=B/'论文撰写/ISME_正文附件查缺补漏_2026-10-30';md=list(csv.DictReader((O/'source_tables/Table_S19_functional_definitions.csv').open(encoding='utf-8-sig')))
lookup={}
for r in md:
 for k in set(re.findall(r'K\d{5}',r['Definition'])):lookup.setdefault(k,[]).append(r['Module'])
counts={};seen=set();n=0
with gzip.open(B/'meta/分析数据_2026-10-27/1_宏基因组功能/02_基因注释/GeneID_KO通路注释.tsv.gz','rt') as f, gzip.open(O/'new_data/Carbon_candidate_GeneID_membership.csv.gz','wt') as out:
 rd=csv.DictReader(f,delimiter='\t');wr=csv.writer(out);wr.writerow(['GeneID','KO_ID','Functional_units'])
 for r in rd:
  ks=set(re.findall(r'K\d{5}',r['KO_ID']))&lookup.keys()
  if ks:
   seen.add(r['GeneID']);n+=1
   for k in ks:counts[k]=counts.get(k,0)+1
   wr.writerow([r['GeneID'],';'.join(sorted(ks)),';'.join(sorted({m for k in ks for m in lookup[k]}))])
with (O/'new_data/Table_S55_candidate_KO_gene_coverage.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['KO_ID','Functional_units','Matched_annotation_rows'])
 for k,ms in sorted(lookup.items()):w.writerow([k,';'.join(ms),counts.get(k,0)])
(O/'audit/candidate_gene_count.json').write_text(json.dumps({'candidate_KOs':len(lookup),'unique_gene_ids':len(seen),'matched_annotation_rows':n,'source':'GeneID_KO通路注释.tsv.gz'},indent=2));print('KOs',len(lookup),'genes',len(seen),'rows',n)
