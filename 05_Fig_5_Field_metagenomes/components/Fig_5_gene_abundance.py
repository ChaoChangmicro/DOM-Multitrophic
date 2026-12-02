# Fig 5 | Join annotated gene abundance profiles to the field samples.
from pathlib import Path
import csv, gzip, hashlib, json, os, time

M=Path(__file__).resolve().parent
P=M/'分析数据_2026-10-27'
src=M/'profile.txt'
dest=P/'1_宏基因组功能/04_逐基因丰度/GeneID_丰度_132.tsv.gz'
dest.parent.mkdir(parents=True,exist_ok=True)
with (P/'00_样本主表_132.csv').open(encoding='utf-8-sig') as f: ids=[r['Sample_ID'] for r in csv.DictReader(f)]
start=src.stat();t=time.monotonic();h=hashlib.sha256();n=0;active=0;adjdup=0;unsorted=0;prev=b''
tmp=dest.with_name(dest.name+'.partial')
with src.open('rb',buffering=8*1024*1024) as fi,gzip.open(tmp,'wb',compresslevel=1) as fo:
    first=fi.readline();h.update(first);head=first.decode('utf-8-sig').rstrip('\r\n').split('\t')
    assert head[0]=='GeneID' and len(head)==len(set(head))
    ix=[head.index(s) for s in ids]
    fo.write(('GeneID\t'+'\t'.join(ids)+'\n').encode())
    for line in fi:
        h.update(line)
        row=line.rstrip(b'\r\n').split(b'\t')
        if len(row)!=len(head):raise ValueError(f'Invalid row {n+2}: {len(row)} fields')
        if not row[0] or b'\x00' in line:raise ValueError(f'Invalid bytes at row {n+2}')
        vals=[row[i] for i in ix]
        fo.write(row[0]+b'\t'+b'\t'.join(vals)+b'\n')
        if any(v not in (b'0.000000',b'0',b'0.0') for v in vals):active+=1
        if prev and row[0]==prev:adjdup+=1
        if prev and row[0]<prev:unsorted+=1
        prev=row[0];n+=1
        if n%500000==0:print(json.dumps({'rows':n,'source_GB_read':round(fi.tell()/1e9,2),'elapsed_s':round(time.monotonic()-t)}),flush=True)
end=src.stat()
assert start.st_size==end.st_size and start.st_mtime_ns==end.st_mtime_ns,'Source changed during reading'
tmp.replace(dest)
outsha=hashlib.sha256()
with dest.open('rb') as f:
    for block in iter(lambda:f.read(4*1024*1024),b''):outsha.update(block)
link=P/'1_宏基因组功能/原始来源/profile_全部286样本.tsv'
if not link.exists():link.symlink_to(os.path.relpath(src,link.parent))
qc={'source':str(src),'source_bytes':start.st_size,'source_sha256':h.hexdigest(),'source_samples':len(head)-1,'paired_samples':len(ids),'rows':n,'nonzero_rows_in_paired_samples':active,'adjacent_duplicate_geneids':adjdup,'out_of_order_geneids':unsorted,'row_width_validated':True,'source_unchanged_during_read':True,'values_preserved_as_text':True,'normalization':'not specified by source header','output':str(dest),'output_sha256':outsha.hexdigest(),'elapsed_seconds':round(time.monotonic()-t)}
(P/'00_基因丰度接入核查.json').write_text(json.dumps(qc,ensure_ascii=False,indent=2))
manifest=P/'00_文件来源与校验.csv'
with manifest.open(encoding='utf-8-sig') as f:r=csv.DictReader(f);fields=r.fieldnames;rows=list(r)
rows=[r for r in rows if r['file'] not in [str(dest.relative_to(P)),str(link.relative_to(P))]]
rows.append(dict(file=str(dest.relative_to(P)),source=str(src),operation='select/reorder 132 columns; preserve gene rows and decimal text; gzip',rows=n,note='Original full 286-sample table is linked in 原始来源; no normalization',bytes=dest.stat().st_size,sha256=outsha.hexdigest()))
rows.append(dict(file=str(link.relative_to(P)),source=str(src),operation='relative symlink to unchanged source',rows=n,note='Do not move this folder without copying linked profile.txt; source SHA256 recorded',bytes=start.st_size,sha256=h.hexdigest()))
with manifest.open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
status=json.loads((P/'00_整理状态.json').read_text());status.update(gene_abundance_status='imported_132_samples',gene_abundance_rows=n,source_profile='profile.txt',exported_data_files=len(rows))
(P/'00_整理状态.json').write_text(json.dumps(status,ensure_ascii=False,indent=2))
print('DONE',json.dumps(qc,ensure_ascii=False),flush=True)
