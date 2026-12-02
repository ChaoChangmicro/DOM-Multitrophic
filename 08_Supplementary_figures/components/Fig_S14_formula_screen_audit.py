import os
# Fig S14 | Formula-level screening counts, completeness and multiplicity.
from pathlib import Path
import pandas as pd
import numpy as np
base=Path('/Users/chaochang/Documents/08DOMmicrobes/1多营养级生物与DOM化学多样性的关系/分析过程/7相关性分析/1范氏图')
out=Path('/Users/chaochang/Documents/08DOMmicrobes/1多营养级生物与DOM化学多样性的关系/论文撰写/结果手稿_2026-10-14/统计核验')
bounds=pd.read_csv(base/'HCOC.csv',index_col=0)
rows=[]
for name in ['archaea_rp','bacteia_rp','fungi','algae','Protozoa','Inver','within_all_num_end','within_pos_num_end','within_neg_num_end','cross_all_num_end','cross_pos_num_end','cross_neg_num_end']:
    p=base/f'{name}.csv'
    d=pd.read_csv(p,index_col=0)
    valid=np.flatnonzero(np.isfinite(d.p.to_numpy()))
    ps=d.p.to_numpy()[valid]
    order=np.argsort(ps)
    qq=np.empty(len(ps))
    qq[order]=np.minimum(1,np.minimum.accumulate((ps[order]*len(ps)/np.arange(1,len(ps)+1))[::-1])[::-1])
    q=np.full(len(d),np.nan)
    q[valid]=qq
    d['q_BH']=q
    dh=d.loc[d.index.intersection(bounds.index)]
    z=dh[dh.p<.05]; b=dh[dh.q_BH<.05]
    rows.append(dict(metric=name,matrix_formula_rows=len(d),valid_tests=len(valid),formulas_with_VK_coordinates=len(dh),valid_tests_with_VK_coordinates=int(dh.p.notna().sum()),nominal_p05=len(z),nominal_positive=int(sum(z.r>0)),nominal_negative=int(sum(z.r<0)),BH_q05=len(b),BH_positive=int(sum(b.r>0)),BH_negative=int(sum(b.r<0)),max_abs_r=max(abs(d.r.dropna())),source=str(p.resolve())))
    d.to_csv(out/f'分子关联完整_{name}.csv')
pd.DataFrame(rows).to_csv(out/'15_分子Pearson关联数量复核.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
