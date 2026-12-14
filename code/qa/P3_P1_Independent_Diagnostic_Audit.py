#!/usr/bin/env python3
"""Read-only diagnostic summaries; no R invocation, models or new hypothesis tests.
Usage: python P3_P1_Independent_Diagnostic_Audit.py INPUT_ZIP OUTPUT_DIR
Requires Python, numpy, pandas, scipy; output directory must not exist.
"""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
from io import BytesIO
import sys, json, math
import numpy as np
import pandas as pd
from scipy.stats import f
P=Path(sys.argv[1]); O=Path(sys.argv[2]); assert not O.exists()
EXPECTED='0a92291553b9c87df674625677e5377362d782775542df9b0f9f2d85aff8d837'
MANIFEST='bb0d9364f22aa181b70ef60ea218fbdf79d3a5cc79e4cf8bc56f80ee17bd851b'
assert sha256(P.read_bytes()).hexdigest()==EXPECTED and P.stat().st_size==15166951
Z=ZipFile(P); assert Z.testzip() is None
m=Z.read('SHA256SUMS.txt'); assert sha256(m).hexdigest()==MANIFEST
items=[(h,n) for h,n in [x.split(maxsplit=1) for x in m.decode().splitlines()]]
assert len(items)==55 and len(Z.namelist())==56 and set(n for h,n in items)==set(Z.namelist())-{'SHA256SUMS.txt'}
for h,n in items: assert sha256(Z.read(n)).hexdigest()==h

def read(n,**kw):return pd.read_csv(BytesIO(Z.read(n)),sep='\t',**kw)
raw=read('counts.tsv',dtype={'Gene':str}).set_index('Gene'); design=read('design.tsv').set_index('sample_id')
assert list(raw.columns)==list(design.index) and raw.shape==(23930,14) and raw.index.is_unique
assert np.issubdtype(raw.values.dtype,np.integer) and np.all(raw.values>=0)
cs=['C1','C2','S1']; ids={c:design.index[(design.primary_stratum==c) if c!='S1' else (design.same_chip_C1_include==1)].tolist() for c in cs}
assert len(ids['C1'])==len(ids['C2'])==7 and len(ids['S1'])==6
keep={c:(raw[ids[c]].ge(10).sum(axis=1)>=3) for c in ['C1','C2']};keep['S1']=keep['C1']
D={c:read(c+'_full_results.tsv',dtype={'gene':str}).set_index('gene') for c in cs}
for c in cs:
 assert list(D[c].index)==list(raw.index) and np.array_equal(D[c].prefilter_keep,keep[c])
Q={}; N={}; F={}; DIST={}; PCA={}; sample_rows=[]; priority_rows=[]; mask_rows=[]
priority=['Rgs2','Ccl2','Nfkbia','Nppb','Nppa','Calm1','Calm2','Stub1','Pln']
def maxerr(x,y): return float(np.max(np.abs(x-y)))
def num(x):return float(x) if np.isfinite(x) else None
for c in cs:
 d=D[c]; sub=raw.loc[keep[c],ids[c]]; s=read(c+'_size_factors.tsv').set_index('sample_id'); assert list(s.index)==ids[c]
 # DESeq2 ratio: exp(median(log counts - log geometric means)), genes positive in all libraries.
 vals=sub.loc[(sub>0).all(axis=1)].to_numpy(dtype=float); logv=np.log(vals); recomputed=np.exp(np.median(logv-logv.mean(axis=1,keepdims=True),axis=0))
 sf=s.size_factor.to_numpy(); assert np.allclose(sf,recomputed,rtol=1e-10,atol=1e-12)
 norm=read(c+'_normalized_counts.tsv',dtype={'gene':str}).set_index('gene'); assert list(norm.index)==list(sub.index) and list(norm.columns)==ids[c]; expected=sub.to_numpy()/sf
 assert np.allclose(norm.to_numpy(),expected,rtol=1e-11,atol=1e-10)
 bm=d.loc[sub.index,'baseMean'].to_numpy(); assert np.allclose(bm,expected.mean(axis=1),rtol=1e-11,atol=1e-10)
 N[c]=norm; F[c]=s
 diag=read(c+'_dispersion_cooks_diagnostics.tsv',dtype={'gene':str}).set_index('gene'); assert list(diag.index)==list(sub.index)
 assert np.isfinite(diag.dispersion).all() and (diag.dispersion>0).all()
 cooks_cut=float(f.ppf(.99,2,len(ids[c])-2)); cooks_gt=diag.max_cooks.gt(cooks_cut)
 rawmask=d.status.eq('COOKS_MASKED'); assert rawmask.sum()==len(d.loc[rawmask]);
 for g in d.index[rawmask]: mask_rows.append({'contrast':c,'gene':g,'max_cooks':diag.loc[g,'max_cooks'],'nominal_F_cutoff':cooks_cut,'status':d.loc[g,'status']})
 pca=read(c+'_VST_PCA.tsv').set_index('sample_id'); dist=read(c+'_VST_sample_distances.tsv').set_index('sample_id'); assert list(pca.index)==ids[c] and list(dist.index)==list(dist.columns)==ids[c]
 assert np.allclose(dist.values,dist.values.T,atol=1e-12) and np.allclose(np.diag(dist),0) and (dist.values>=0).all().all()
 pv=read(c+'_PCA_variance.tsv'); pg=read(c+'_PCA_genes.tsv'); assert len(pg)==500 and pg.gene.is_unique and set(pg.gene)<=set(sub.index) and np.isclose(pv.percent_variance.sum(),100)
 assert np.isclose(pca.PC1.sum(),0,atol=1e-9) and np.isclose(pca.PC2.sum(),0,atol=1e-9)
 assert np.isclose((pca.PC1**2).sum()/(pca.PC2**2).sum(),pv.percent_variance.iloc[0]/pv.percent_variance.iloc[1])
 DIST[c]=dist; PCA[c]=pca
 for sid in ids[c]:
  ds=dist.loc[sid].drop(sid); sample_rows.append({'contrast':c,'sample_id':sid,'chip':design.loc[sid,'chip'],'ethanol':int(design.loc[sid,'ethanol']),'assigned_count_sum':int(raw[sid].sum()),'size_factor':s.loc[sid,'size_factor'],'PC1':pca.loc[sid,'PC1'],'PC2':pca.loc[sid,'PC2'],'nearest_sample':ds.idxmin(),'nearest_distance':ds.min(),'mean_distance_to_others':ds.mean(),'max_distance':ds.max()})
 for g in priority:
  if g not in norm.index:continue
  for e in [0,1]:
   sids=[i for i in ids[c] if design.loc[i,'ethanol']==e]; a=norm.loc[g,sids]; priority_rows.append({'contrast':c,'gene':g,'ethanol':e,'n':len(a),'min_normalized':a.min(),'median_normalized':a.median(),'max_normalized':a.max(),'individual_normalized_counts':';'.join(f'{i}:{a[i]:.8g}' for i in sids)})
 sig=d.GW_BH.lt(.05); joint=d.primary_joint_rawP_BH.lt(.05)
 panel=d.panel_BH.lt(.05)
 Q[c]={'prefilter':int(keep[c].sum()),'all_positive_ratio_genes':len(vals),'size_factor_min':float(sf.min()),'size_factor_max':float(sf.max()),'size_factor_max_abs_error':maxerr(sf,recomputed),'normalized_max_abs_error':maxerr(norm.values,expected),'baseMean_max_abs_error':maxerr(bm,expected.mean(axis=1)),'dispersion_min':float(diag.dispersion.min()),'dispersion_median':float(diag.dispersion.median()),'dispersion_max':float(diag.dispersion.max()),'disp_gene_est_le_1e_8_approx':int((diag.disp_gene_est<=1.00001e-8).sum()),'disp_outlier_true':int(diag.disp_outlier.eq(True).sum()),'disp_outlier_na':int(diag.disp_outlier.isna().sum()),'beta_conv_true':int(diag.beta_conv.eq(True).sum()),'beta_conv_false':int(diag.beta_conv.eq(False).sum()),'beta_conv_na':int(diag.beta_conv.isna().sum()),'max_cooks_na':int(diag.max_cooks.isna().sum()),'max_cooks_gt_nominal_F_cutoff':int(cooks_gt.sum()),'cooks_masked':int(rawmask.sum()),'nominal_F_cutoff':cooks_cut,'max_cooks':num(diag.max_cooks.max()),'PC1_pct':float(pv.percent_variance.iloc[0]),'PC2_pct':float(pv.percent_variance.iloc[1]),'GW_up':int((sig&d.log2FC.gt(0)).sum()),'GW_down':int((sig&d.log2FC.lt(0)).sum()),'combined_primary_up':int((joint&d.log2FC.gt(0)).sum()),'combined_primary_down':int((joint&d.log2FC.lt(0)).sum()),'panel_sig':d.index[panel].tolist(),'GW_panel_sig':d.index[sig&d.panel_BH.notna()].tolist()}

def summarize_pair(a,b):
 x,y=D[a],D[b]; finite=x.log2FC.notna()&y.log2FC.notna(); rawboth=x.raw_P.notna()&y.raw_P.notna(); both=x.GW_BH.notna()&y.GW_BH.notna(); sigx=x.GW_BH.lt(.05);sigy=y.GW_BH.lt(.05); same=np.sign(x.log2FC)==np.sign(y.log2FC); delta=(y.log2FC-x.log2FC).abs(); shared=sigx&sigy
 def stats(mask):
  return {'n':int(mask.sum()),'same_direction':int((mask&same).sum()),'pearson_LFC':float(x.loc[mask,'log2FC'].corr(y.loc[mask,'log2FC'])),'spearman_LFC':float(x.loc[mask,'log2FC'].corr(y.loc[mask,'log2FC'],method='spearman')),'median_abs_LFC_change':float(delta[mask].median()),'p90_abs_LFC_change':float(delta[mask].quantile(.9)),'abs_change_gt_1':int((mask&delta.gt(1)).sum())}
 return {'finite':stats(finite),'raw_P_both':stats(rawboth),'GW_BH_both':stats(both),'a_significant':int(sigx.sum()),'b_significant':int(sigy.sum()),'both_significant':int(shared.sum()),'both_significant_same_direction':int((shared&same).sum()),'a_sig_b_GW_available':int((sigx&y.GW_BH.notna()).sum()),'a_sig_b_GW_unavailable':int((sigx&y.GW_BH.isna()).sum()),'b_sig_a_GW_available':int((sigy&x.GW_BH.notna()).sum()),'a_sig_finite_b_same_direction':int((sigx&finite&same).sum()),'a_sig_finite_b_n':int((sigx&finite).sum()),'a_sig_b_status_counts':{str(k):int(v) for k,v in y.loc[sigx,'status'].value_counts().items()},'a_sig_b_panel_only':int((sigx&~sigy&y.panel_BH.lt(.05)).sum()),'a_sig_b_sig_both_available':int((sigx&sigy&both).sum())}
S=summarize_pair('C1','S1'); cross=summarize_pair('C1','C2')
J1=D['C1'].primary_joint_rawP_BH.lt(.05); J2=D['C2'].primary_joint_rawP_BH.lt(.05); J={'C1':int(J1.sum()),'C2':int(J2.sum()),'distinct_genes':int((J1|J2).sum()),'shared_genes':int((J1&J2).sum()),'shared_same_direction':int((J1&J2&(np.sign(D['C1'].log2FC)==np.sign(D['C2'].log2FC))).sum())}
result={'source_sha256':EXPECTED,'manifest_sha256':MANIFEST,'signed_members':55,'diagnostics':Q,'C1_S1':S,'C1_C2_descriptive_only':cross,'joint_primary':J}
O.mkdir(parents=True); (O/'P3_P1_Diagnostic_Summary.json').write_text(json.dumps(result,indent=2)+'\n')
pd.DataFrame(sample_rows).to_csv(O/'P3_P1_Sample_Diagnostics.tsv',sep='\t',index=False); pd.DataFrame(priority_rows).to_csv(O/'P3_P1_Priority_Normalized_Counts.tsv',sep='\t',index=False); pd.DataFrame(mask_rows).to_csv(O/'P3_P1_Cook_Masked_Genes.tsv',sep='\t',index=False)
# Carry forward a compact contrast-specific prioritization table, retaining missingness.
panel=read('target22_all_contrasts.tsv'); panel.to_csv(O/'P3_P1_Exact_Panel_Readback.tsv',sep='\t',index=False,na_rep='NA',float_format='%.15g')
print(json.dumps(result,indent=2)); print('PASS_READ_ONLY_DIAGNOSTICS_NO_MODEL_REFIT')
