#!/usr/bin/env python3
"""Independent arithmetic and output-custody readback; never invokes R or fits models."""
import argparse
import csv
import hashlib
import json
import math
import re
import sys
from collections import Counter
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

OUT = Path('/home/rmaghembe/Alcohol_systems_biology/R10_R8_R1_P2_C1_C2_S1_20261129')
DL = Path('/mnt/c/Users/REUBEN MAGHEMBE/Downloads')
MANIFEST_SHA = 'bb0d9364f22aa181b70ef60ea218fbdf79d3a5cc79e4cf8bc56f80ee17bd851b'
RELEASE_SHA = 'bfe612b82a02675f066596eaa907ba3b7e994c8be75277cfc02d842b6aa64681'
SOURCE_SHA = '73ddcc363ede9005c8f6ef96c12554a3115b8bbe258c83a6de083a520705fe56'
DESIGN_SHA = '26bcc3d99b233b0b26893be82590e1e37608cd99a0e70f8835dfa001b85ce926'
R_SHA = '8b9295ef3a621ef0d28ca6907a888151f617591e7d9856ba289621e827ed4bd4'
PROTOCOL_SHA = 'eecf47e32d57606d1f9a2c52b8aebfbb07d3f707473af4d2d3573ca2b86a5c14'
PANEL = 'Camk2d Ryr2 Atp2a2 Pln Calm1 Calm2 Calm3 Nppa Npr1 Prkg1 Rgs2 Nppb Ccl2 Ccr2 Nfkbia Il6 Tnf Il1b Nlrp3 Lamp2 Hspa8 Stub1'.split()
SAMPLES = 'ConSal1 ConSal2 ConSal4 ConEtOH1 ConEtOH2 ConEtOH3 ConEtOH4 AntiSal1 AntiSal3 AntiSal4 AntiEtOH1 AntiEtOH2 AntiEtOH3 AntiEtOH4'.split()
SUMS = [3100038,7721058,4182641,5234226,5933780,3412877,4152772,1348779,4765501,5406404,5456673,5287472,4804494,2900733]
TAGS = ('C1','C2','S1')
EXPECTED = {'C1':(10816,10805,10385,420,11,15,691,3), 'C2':(10800,10800,10800,0,0,15,134,7), 'S1':(10816,10816,5154,5662,0,15,51,2)}
NUMCOLS = ('baseMean','log2FC','SE','Wald_stat','raw_P','GW_BH','Wald95_lower','Wald95_upper','panel_BH','primary_joint_rawP_BH')
MAX_FILE = 128*1024*1024
MAX_TOTAL = 512*1024*1024

def req(ok,msg):
    if not ok: raise RuntimeError(msg)

def hashstream(f):
    h=hashlib.sha256()
    for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def hashfile(p):
    with p.open('rb') as f:return hashstream(f)

def regular(p):
    req(p.is_file() and not p.is_symlink() and 0<p.stat().st_size<=MAX_FILE,'FILE_BOUND:'+str(p))

def rows(n):
    with (OUT/n).open(encoding='utf-8',newline='') as f:
        r=csv.DictReader(f,delimiter='\t')
        req(r.fieldnames is not None and len(r.fieldnames)==len(set(r.fieldnames)),'HEADER:'+n)
        result=list(r)
    req(all(None not in x and None not in x.values() for x in result),'ROW_SCHEMA:'+n)
    return result

def num(x):
    if x=='NA':return None
    v=float(x);req(math.isfinite(v),'NONFINITE_NUMERIC:'+x);return v

def close(a,b):
    if a is None or b is None:return a is b
    return math.isclose(a,b,rel_tol=2e-9,abs_tol=2e-12)

def eqnum(a,b,msg):req(close(a,b),msg+':'+repr((a,b)))

def bh(pairs):
    """BH on a declared family of unique keys and finite p-values, no model."""
    pairs=list(pairs);req(len({k for k,v in pairs})==len(pairs),'BH_DUPLICATE_KEY')
    req(all(math.isfinite(v) and 0<=v<=1 for k,v in pairs),'BH_INVALID_P')
    s=sorted(pairs,key=lambda kv:kv[1]);n=len(s);q=1.0;ret={}
    for j in range(n-1,-1,-1):
        k,v=s[j];q=min(q,n*v/(j+1));ret[k]=q
    return ret

def selftest():
    r=bh([('a',.01),('b',.04),('c',.03),('d',.002)])
    for k,v in {'a':.02,'b':.04,'c':.04,'d':.008}.items():eqnum(r[k],v,'BH_FIXTURE')
    req(bh([])=={},'EMPTY_BH');req(bh([('a',0),('b',.5),('c',.5)])=={'a':0,'b':.5,'c':.5},'TIE_BH')
    for bad in [[('a',-.01)],[('a',float('nan'))],[('a',.01),('a',.02)]]:
        try:bh(bad)
        except RuntimeError:pass
        else:raise RuntimeError('BAD_BH_FIXTURE_ACCEPTED')
    print('BH_ARITHMETIC_SELFTEST=PASS')

def authenticate():
    req(OUT.is_dir() and not OUT.is_symlink(),'OUTPUT_DIRECTORY')
    m=OUT/'SHA256SUMS.txt';regular(m);req(hashfile(m)==MANIFEST_SHA,'ORIGINAL_MANIFEST_DIGEST')
    signed={}
    for l in m.read_text(encoding='utf-8').splitlines():
        match=re.fullmatch(r'([0-9a-f]{64})  ([A-Za-z0-9_.-]+)',l);req(match is not None,'MANIFEST_LINE')
        h,n=match.groups();req(n not in signed and n not in ('.','..','SHA256SUMS.txt'),'MANIFEST_NAME:'+n);signed[n]=h
    req(len(signed)==55,'MANIFEST_COUNT');req({p.name for p in OUT.iterdir()}==set(signed)|{'SHA256SUMS.txt'},'OUTPUT_MEMBERSHIP')
    for n in signed:regular(OUT/n)
    req(sum((OUT/n).stat().st_size for n in signed)<=MAX_TOTAL,'AGGREGATE_SIZE')
    for n,h in signed.items():req(hashfile(OUT/n)==h,'PAYLOAD_HASH:'+n)
    req(signed['design.tsv']==DESIGN_SHA and signed['R10_R8_R1_P2_Analysis.R']==R_SHA and signed['Alcohol_R10_R8_R1_14Mouse_Analysis_Protocol_v2_20261129.md']==PROTOCOL_SHA,'LOCKED_INPUT_DIGESTS')
    status=json.loads((OUT/'status.json').read_text());receipt=json.loads((OUT/'source_receipt.json').read_text());conv=json.loads((OUT/'conversion_receipt.json').read_text())
    req(status['status']=='PASS_P2_EXECUTION_PENDING_INDEPENDENT_QA' and status['scope']==list(TAGS) and status['joint_factorial_fit'] is False,'STATUS_SCOPE')
    req(status['source_sha256']==SOURCE_SHA and status['release_package_sha256']==RELEASE_SHA,'STATUS_IDENTITY')
    req(receipt['source_sha256']==SOURCE_SHA and receipt['release_package_sha256']==RELEASE_SHA and receipt['authorization']=='C1_C2_S1_ONLY' and receipt['design_sha256']==DESIGN_SHA and receipt['R_script_sha256']==R_SHA and receipt['protocol_sha256']==PROTOCOL_SHA,'SOURCE_RECEIPT')
    req(conv['counts_tsv_sha256']==signed['counts.tsv'] and conv['gene_rows']==23930 and conv['count_cells']==335020,'CONVERSION_RECEIPT')
    req('R_PARSE=PASS' in (OUT/'R_parse.log').read_text(),'PARSE_MARKER')
    log=(OUT/'R_execution.log').read_text()
    req(all(log.count('BEGIN_CONTRAST='+t)==1 and log.count('COMPLETED_CONTRAST='+t)==1 for t in TAGS),'CONTRAST_MARKERS')
    req('FINAL_R_STATUS=PASS_C1_C2_S1_MODEL_OUTPUTS_CREATED_PENDING_QA' in log and 'JOINT_FACTORIAL_FIT=NO' in log,'R_FINAL_MARKER')
    print('P2_OUTPUT_MANIFEST=55_OF_55_PASS');print('ORIGINAL_MANIFEST_SHA256='+MANIFEST_SHA)
    return signed

def audit_counts():
    design=rows('design.tsv');req([x['sample_id'] for x in design]==SAMPLES,'DESIGN_ORDER')
    req([x['chip'] for x in design]==['S5X-312','S5X-334']+['S5X-312']*5+['S5X-313']*7,'DESIGN_CHIPS')
    ids={'C1':[i for i,x in enumerate(design) if x['primary_stratum']=='C1'],'C2':[i for i,x in enumerate(design) if x['primary_stratum']=='C2']}
    req(ids=={'C1':list(range(7)),'C2':list(range(7,14))},'STRATUM_ORDER')
    req([i for i,x in enumerate(design) if x['same_chip_C1_include']=='1']==[0,2,3,4,5,6],'S1_SAMPLE_IDS')
    gene_order=[];seen=set();keeps={t:set() for t in TAGS};sums=[0]*14
    with (OUT/'counts.tsv').open(encoding='utf-8',newline='') as f:
        r=csv.reader(f,delimiter='\t');req(next(r)==['Gene']+SAMPLES,'COUNT_HEADER')
        for row in r:
            req(len(row)==15 and row[0].strip() and row[0] not in seen,'COUNT_ROW_ID');g=row[0];seen.add(g);gene_order.append(g)
            req(all(re.fullmatch(r'[0-9]+',v) for v in row[1:]),'COUNT_NOT_INTEGER:'+g);v=list(map(int,row[1:]));req(all(x<=2147483647 for x in v),'COUNT_RANGE:'+g)
            sums=[a+b for a,b in zip(sums,v)]
            for t in ('C1','C2'):
                if sum(v[i]>=10 for i in ids[t])>=3:keeps[t].add(g)
    keeps['S1']=keeps['C1'].copy()
    req(len(gene_order)==23930 and sums==SUMS,'COUNTS_TOTALS');req(set(PANEL)-seen=={'Calm3','Hspa8'},'MISSING_PANEL')
    frozen=rows('frozen_prefilter_universes.tsv');req([r['gene'] for r in frozen]==gene_order,'FROZEN_PREFILTER_ORDER')
    for r in frozen:
        for t in TAGS:req(r[t+'_prefilter']==('TRUE' if r['gene'] in keeps[t] else 'FALSE'),'PREFILTER_UNIVERSE:'+t+':'+r['gene'])
    print('COUNT_ALIGNMENT=PASS_23930_ROWS_335020_CELLS');print('PREFILTER_RECOMPUTATION=PASS_C1_C2_S1')
    return gene_order,keeps

def compare_fields(a,b,fields,msg):
    for f in fields:
        if f in NUMCOLS:eqnum(num(a[f]),num(b[f]),msg+':'+f)
        else:req(a[f]==b[f],msg+':'+f)

def audit_results(order,keeps):
    summaries=rows('contrast_family_summary.tsv');req([x['contrast'] for x in summaries]==list(TAGS),'SUMMARY_SCOPE')
    panels=rows('target22_all_contrasts.tsv');req(len(panels)==66 and [(x['contrast'],x['gene']) for x in panels]==[(t,g) for t in TAGS for g in PANEL],'PANEL_ORDER')
    pmap={(x['contrast'],x['gene']):x for x in panels};full={};primary=[];z95=1.959963984540054
    for t,s in zip(TAGS,summaries):
        f=rows(t+'_full_results.tsv');req([r['gene'] for r in f]==order,'RESULT_ORDER:'+t);d={r['gene']:r for r in f};full[t]=d
        pre=rows(t+'_model_results_before_combined_BH.tsv');req([r['gene'] for r in pre]==order,'BEFORE_COMBINED_ORDER:'+t)
        for a,b in zip(f,pre):
            compare_fields(a,b,[c for c in a if c!='primary_joint_rawP_BH'],'BEFORE_COMBINED:'+t+':'+a['gene'])
            req(b['primary_joint_rawP_BH']=='NA','PRECOMBINED_FIELD')
        threshold=num(s['independent_filter_threshold']);req(threshold is not None,'FILTER_THRESHOLD:'+t)
        raw=[];gw=[];target=[];statuses=Counter()
        for g,r in d.items():
            v={k:num(r[k]) for k in NUMCOLS};p=v['raw_P'];q=v['GW_BH'];st=r['status'];statuses[st]+=1
            keep=g in keeps[t];req(r['prefilter_keep']==('TRUE' if keep else 'FALSE'),'RESULT_PREFILTER:'+t+':'+g)
            if not keep:req(st=='PREFILTERED' and all(x is None for x in v.values()),'PREFILTER_STATE:'+t+':'+g)
            if p is not None:
                req(keep and 0<=p<=1 and v['baseMean'] is not None,'RAW_P_STATE:'+t+':'+g);raw.append((g,p))
                above=v['baseMean']>=threshold
                # Numeric export rounding at an exact filter boundary can be very small.
                if close(v['baseMean'],threshold) and q is not None:above=True
                req(above==(q is not None),'INDEPENDENT_FILTER_MEMBERSHIP:'+t+':'+g)
                req(st==('BH_AVAILABLE' if above else 'INDEPENDENT_FILTERED'),'AVAILABLE_STATUS:'+t+':'+g)
                if above:gw.append((g,p))
                if g in PANEL:target.append((g,p))
                if t!='S1':primary.append(((t,g),p))
                if v['Wald_stat'] is not None:eqnum(p,math.erfc(abs(v['Wald_stat'])/math.sqrt(2)),'WALD_P:'+t+':'+g)
            else:req(q is None and st in ('PREFILTERED','COOKS_MASKED','RAW_P_NA_OTHER','ALL_ZERO'),'NA_P_STATE:'+t+':'+g)
            if v['log2FC'] is not None and v['SE'] is not None:
                req(v['SE']>=0,'NEGATIVE_SE');eqnum(v['Wald95_lower'],v['log2FC']-z95*v['SE'],'CI_LOWER:'+t+':'+g);eqnum(v['Wald95_upper'],v['log2FC']+z95*v['SE'],'CI_UPPER:'+t+':'+g)
            if t=='S1':req(v['primary_joint_rawP_BH'] is None,'S1_JOINT_BH')
        qg=bh(gw);qp=bh(target)
        for g,r in d.items():
            eqnum(num(r['GW_BH']),qg.get(g),'GW_BH:'+t+':'+g);eqnum(num(r['panel_BH']),qp.get(g),'PANEL_BH:'+t+':'+g)
        for g in PANEL:
            r=pmap[t,g]
            if g in d:compare_fields(r,d[g],['prefilter_keep','status',*NUMCOLS],'PANEL_MATCH:'+t+':'+g)
            else:req(r['status']=='EXACT_SYMBOL_UNAVAILABLE' and all(r[k]=='NA' for k in NUMCOLS),'UNAVAILABLE_PANEL:'+t+':'+g)
        vals=(len(keeps[t]),len(raw),len(gw),statuses['INDEPENDENT_FILTERED'],statuses['COOKS_MASKED'],len(target),sum(q<.05 for q in qg.values()),sum(q<.05 for q in qp.values()))
        cols=('prefilter_genes','raw_P_available','GW_BH_available','independent_filtered','cooks_masked','panel_m','GW_FDR_lt_0_05','panel_FDR_lt_0_05')
        req(vals==EXPECTED[t] and vals==tuple(int(s[c]) for c in cols),'SUMMARY_ARITHMETIC:'+t)
        req(int(s['raw_P_at_or_above_filter_threshold'])==len(gw) and int(s['raw_P_NA_other'])==statuses['RAW_P_NA_OTHER'] and int(s['all_zero'])==statuses['ALL_ZERO'],'SUMMARY_NA_STATES:'+t)
        req((int(s['samples']),int(s['saline']),int(s['ethanol']))==((6,2,4) if t=='S1' else (7,3,4)) and s['realized_dispersion_fit']=='parametric','SUMMARY_DESIGN:'+t)
        print('CONTRAST_ARITHMETIC_PASS='+t+';GW_m='+str(len(gw))+';PANEL_m='+str(len(target)))
    joint=bh(primary);req(len(joint)==21605,'COMBINED_PRIMARY_M')
    for t in ('C1','C2'):
        for g,r in full[t].items():eqnum(num(r['primary_joint_rawP_BH']),joint.get((t,g)),'COMBINED_BH:'+t+':'+g)
    j=rows('primary_combined_BH_summary.tsv');req(len(j)==1 and (int(j[0]['C1_m']),int(j[0]['C2_m']),int(j[0]['m']),int(j[0]['BH_lt_0_05']))==(10805,10800,len(joint),sum(q<.05 for q in joint.values())),'COMBINED_SUMMARY')
    print('COMBINED_PRIMARY_BH=PASS;M='+str(len(joint))+';FDR_LT_0_05='+str(sum(q<.05 for q in joint.values())))
    comp=rows('C1_S1_sensitivity_influence.tsv');req(len(comp)==len(order) and {r['gene'] for r in comp}==set(order),'SENSITIVITY_ROWS')
    comparable=agree=0
    for r in comp:
        g=r['gene'];a=full['C1'][g];b=full['S1'][g]
        for tag,src in [('C1',a),('S1',b)]:
            req(r['status_'+tag]==src['status'],'SENSITIVITY_STATUS:'+g)
            for k in ('log2FC','SE','Wald95_lower','Wald95_upper','raw_P','GW_BH','panel_BH'):eqnum(num(r[k+'_'+tag]),num(src[k]),'SENSITIVITY_VALUE:'+g+':'+tag+':'+k)
        x,y=num(a['log2FC']),num(b['log2FC'])
        if x is None or y is None:req(r['direction_agreement']=='NA' and r['S1_minus_C1_log2FC']=='NA','SENSITIVITY_NA:'+g)
        else:
            same=(x>0)-(x<0)==(y>0)-(y<0);eqnum(num(r['S1_minus_C1_log2FC']),y-x,'SENSITIVITY_DELTA:'+g);req(r['direction_agreement']==('TRUE' if same else 'FALSE'),'SENSITIVITY_DIRECTION:'+g);comparable+=1;agree+=same
    print('SENSITIVITY_TABLE=PASS;FINITE_LFC_PAIRS='+str(comparable)+';DIRECTION_AGREEMENT='+str(agree))
    print('PRIORITY_AND_PANEL_RESULTS_BEGIN')
    fields=['contrast','gene','status','log2FC','SE','Wald95_lower','Wald95_upper','raw_P','GW_BH','panel_BH','primary_joint_rawP_BH']
    w=csv.DictWriter(sys.stdout,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore');w.writeheader()
    for t in TAGS:
        for g in PANEL:w.writerow(pmap[t,g])
    print('PRIORITY_AND_PANEL_RESULTS_END')
    for t in TAGS:
        print('SIZE_FACTORS_'+t+'='+json.dumps(rows(t+'_size_factors.tsv'),separators=(',',':')))
        print('PCA_VARIANCE_'+t+'='+json.dumps(rows(t+'_PCA_variance.tsv')[:2],separators=(',',':')))
    print('ARITHMETIC_QA=PASS;MODEL_REFIT=NO;FULL_DIAGNOSTIC_REVIEW=PENDING')

def export(signed):
    req(DL.is_dir(),'DOWNLOADS_DIRECTORY')
    dst=DL/'Alcohol_R10_R8_R1_P3_P0_P2_Exact_Output_Evidence_20261129.zip';side=Path(str(dst)+'.sha256')
    req(not dst.exists() and not dst.is_symlink() and not side.exists() and not side.is_symlink(),'EXPORT_ALREADY_EXISTS_NO_OVERWRITE')
    payload={**signed,'SHA256SUMS.txt':MANIFEST_SHA}
    # Exclusive creation; source directory stays read-only. No retry or deletion on failure.
    with dst.open('xb') as f:
        with ZipFile(f,'w',compression=ZIP_DEFLATED,compresslevel=6) as z:
            for n in sorted(payload):z.write(OUT/n,arcname=n)
    with ZipFile(dst) as z:
        req(len(z.namelist())==56 and set(z.namelist())==set(payload) and z.testzip() is None,'EXPORT_CRC_OR_MEMBERSHIP')
        for n,h in payload.items():
            with z.open(n) as f:req(hashstream(f)==h,'EXPORT_MEMBER_HASH:'+n)
            req(hashfile(OUT/n)==h,'SOURCE_CHANGED:'+n)
    digest=hashfile(dst)
    with side.open('x',encoding='ascii',newline='\n') as f:f.write(digest+'  '+dst.name+'\n')
    print('EXPORT_MEMBERS=56_OF_56_PASS');print('EXPORT_PATH='+str(dst));print('EXPORT_BYTES='+str(dst.stat().st_size));print('EXPORT_SHA256='+digest)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--capture',action='store_true');p.add_argument('--selftest',action='store_true');a=p.parse_args()
    selftest()
    if a.selftest:return
    print('GATE=ALCOHOL_R10_R8_R1_P3_P0');print('MODE=READONLY_P2_ARITHMETIC_QA_NO_R_NO_MODELS')
    signed=authenticate();order,keeps=audit_counts();audit_results(order,keeps)
    if a.capture:export(signed)
    print('SOURCE_WRITES=0');print('EXPRESSION_MODELS=0');print('FINAL_STATUS=PASS_P3_P0_ARITHMETIC_QA__HOLD_DIAGNOSTIC_AND_BIOLOGICAL_ADJUDICATION')

if __name__=='__main__':
    try:main()
    except Exception as e:print('FINAL_STATUS=HOLD_P3_P0:'+repr(e),file=sys.stderr);sys.exit(2)
