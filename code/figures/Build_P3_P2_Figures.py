#!/usr/bin/env python3
"""Rebuild the five working figures from the two authenticated predecessor archives; no models."""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
from io import BytesIO
import json, argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Rectangle, Patch
from matplotlib.colors import TwoSlopeNorm

ap=argparse.ArgumentParser(); ap.add_argument('--input-dir',type=Path,required=True); ap.add_argument('--out',type=Path,required=True); ap.add_argument('--preview-dir',type=Path); ap.add_argument('--dpi',type=int,default=1200); args=ap.parse_args()
OUT=args.out; OUT.mkdir(parents=True,exist_ok=True)
PRE=args.preview_dir
if PRE: PRE.mkdir(parents=True,exist_ok=True)
P1='Alcohol_R10_R8_R1_P3_P1_Diagnostic_and_Successor_20261129.zip'; P0='Alcohol_R10_R8_R1_P3_P0_P2_Exact_Output_Evidence_20261129.zip'
def verified(p,h,n):
 assert sha256(p.read_bytes()).hexdigest()==h, f'wrong archive: {p}'
 z=ZipFile(p); assert z.testzip() is None
 m={b.lstrip('*'):a for a,b in (r.split(maxsplit=1) for r in z.read('SHA256SUMS.txt').decode().splitlines())}
 assert len(m)==n and set(z.namelist())==set(m)|{'SHA256SUMS.txt'}
 for k,v in m.items(): assert sha256(z.read(k)).hexdigest()==v,k
 return z
p1=verified(args.input_dir/P1,'871a4de7a6c1f0be8b550d488d108b1c0ec456b160469e7bc5568681ee202eb7',18)
p0=verified(args.input_dir/P0,'0a92291553b9c87df674625677e5377362d782775542df9b0f9f2d85aff8d837',55)
assert p1.read('IMMUTABLE_PREDECESSORS/'+P0)==(args.input_dir/P0).read_bytes()
def read(z,n): return pd.read_csv(BytesIO(z.read(n)),sep='\t')
C=['C1','C2','S1']; full={c:read(p0,c+'_full_results.tsv') for c in C}; panel=read(p0,'target22_all_contrasts.tsv'); cross=read(p1,'P3_P1_Human_Mouse_Panel_Context_Crosswalk.tsv'); sample=read(p1,'P3_P1_Sample_Diagnostics.tsv'); design=read(p0,'design.tsv'); diag=json.loads(p1.read('P3_P1_Diagnostic_Summary.json')); sens=read(p0,'C1_S1_sensitivity_influence.tsv'); family=read(p0,'contrast_family_summary.tsv')
assert len(panel)==66 and len(cross)==22 and all(len(full[c])==23930 for c in C)
assert [(c, int((full[c].GW_BH<.05).sum())) for c in C]==[('C1',691),('C2',134),('S1',51)]
for c in C:
 p=panel[panel.contrast==c].set_index('gene'); f=full[c].set_index('gene')
 for g in p.index.intersection(f.index):
  for k in ['log2FC','SE','raw_P','GW_BH','panel_BH']:
   assert np.isclose(p.loc[g,k],f.loc[g,k],equal_nan=True), (c,g,k)
  for k in ['log2FC','GW_BH','panel_BH']:
   q=cross[cross.mouse_symbol==g].iloc[0][c+'_'+k]; assert np.isclose(q,p.loc[g,k],equal_nan=True),(c,g,k)
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8.5,'axes.labelsize':9,'axes.titlesize':9.2,'axes.titleweight':'normal','xtick.labelsize':8,'ytick.labelsize':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.75,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white','text.color':'#222222','axes.labelcolor':'#222222','xtick.color':'#333333','ytick.color':'#333333'})
INK='#263747'; GREY='#77838c'; LIGHT='#d9e0e5'; BLUE='#346995'; TEAL='#187a78'; ORANGE='#bd7a27'; UP='#b44933'; DOWN='#356ca1'; CHIPS={'S5X-312':BLUE,'S5X-313':TEAL,'S5X-334':ORANGE}; SAL='#6a737d'; ETH='#156d86'; GRADES={'GW':TEAL,'Panel':ORANGE,'NS':GREY}
figmeta=[]
def save(fig,n):
 fig.savefig(OUT/(n+'.svg'),metadata={'Date':None}); fig.savefig(OUT/(n+'.png'),dpi=args.dpi,metadata={'Software':'Matplotlib; frozen P3_P1 output-derived figure'});
 if PRE: fig.savefig(PRE/(n+'.png'),dpi=155)
 figmeta.append({'figure':n,'width_inches':float(fig.get_figwidth()),'height_inches':float(fig.get_figheight()),'dpi':args.dpi}); plt.close(fig); print(n,'PASS',flush=True)
def lbl(ax,letter,x=-.12,y=1.06): ax.text(x,y,letter,transform=ax.transAxes,fontsize=12,fontweight='bold',va='bottom',ha='left')
def box(ax,x,y,w,h,text,fc='white',ec=LIGHT,size=8.4,weight='normal'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.009,rounding_size=0.013',edgecolor=ec,facecolor=fc,lw=.85));ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=size,fontweight=weight,linespacing=1.28)
# Figure 1: final cohort + analytical context, no causal arrows between studies.
f=plt.figure(figsize=(7.25,6.0)); ax=f.add_axes([.05,.51,.90,.45]); ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off');lbl(ax,'A',0,1.025)
ax.text(.06,.96,'Published mouse cohort  |  GSE294937',weight='bold',fontsize=10,va='top');ax.text(.06,.875,'14 independent male mice; 5 g/kg ethanol or saline; myocardium at 3 h',fontsize=8.6)
for k,(title,pret,chip) in enumerate([('C1  Untreated','Saline (n = 3)','S5X-312 / 334'),('C2  Antibiotics (14 days)','Saline (n = 3)','S5X-313')]):
 x=.035+k*.49;ax.text(x+.02,.76,title,weight='bold',fontsize=9)
 for j,grp in enumerate(['Saline','Ethanol']):
  y=.49-j*.255; box(ax,x,y,.455,.205,'',fc='#f7f9fa')
  g=design[(design.primary_stratum==C[k]) & (design.ethanol==j)]
  ax.text(x+.024,y+.145,f'{grp}  (n = {len(g)})',fontsize=8.6,va='center')
  for ii,r in enumerate(g.itertuples()):
   px=x+.055+ii*.095;ax.scatter(px,y+.066,s=68,marker='o',color=CHIPS[r.chip],edgecolor='white',linewidth=.6,zorder=3)
   ax.text(px,y+.01,str(r.sample_id[-1]),fontsize=7.4,ha='center',va='bottom')
ax.text(.035,.155,'S1: S5X-312 only (4 ethanol / 2 saline); omit ConSal2 only.',fontsize=8.5,weight='bold')
for i,(ch,col) in enumerate(CHIPS.items()): ax.scatter(.065+i*.25,.052,s=48,c=col);ax.text(.088+i*.25,.052,ch,va='center',fontsize=8)
ax2=f.add_axes([.05,.08,.90,.35]);ax2.set_xlim(0,1);ax2.set_ylim(0,1);ax2.axis('off');lbl(ax2,'B',0,1.035)
ax2.text(.06,.97,'Separate evidence contexts',fontsize=10,weight='bold',va='top')
for i,(t,body) in enumerate([('GSE218604','Human cardiac spheroids\n~17 mM · 5 weeks\n3 cultures / arm\nHistorical edgeR reanalysis'),('GSE125917','Human iPSC cardiomyocytes\n50 mM · 5 days\n3 libraries / arm\nDeposited estimates'),('GSE195981','Human stem-cell cardiac cells\n100 mM · 24 h\n2 libraries / arm + losartan\nDescriptive ordering')]):
 x=.01+i*.33;box(ax2,x,.36,.315,.47,'',fc='#f7f9fa');ax2.text(x+.1575,.756,t,ha='center',fontsize=8.8,fontweight='bold');ax2.text(x+.1575,.565,body,ha='center',va='center',fontsize=7.5,linespacing=1.3)
box(ax2,.01,.03,.975,.23,'Rhesus PBMCs: resting drinking-group and within-group LPS comparisons\nPublished immune evidence; not paired with cardiac samples',fc='#f7f9fa',size=8.4)
save(f,'Figure_1_Study_design_and_evidence_contexts')
# Figure 2: actual PCA coordinates, count-depth proxy and normalization.
f,ax=plt.subplots(2,3,figsize=(7.25,5.5)); f.subplots_adjust(left=.105,right=.985,bottom=.18,top=.89,wspace=.34,hspace=.61)
short=lambda s: ('S' if 'Sal' in s else 'E')+s[-1]
# manual offset in points, keeps clustered points distinguishable
pcaoffs={'C1':{'ConSal1':(5,6),'ConSal2':(5,-10),'ConSal4':(-5,6),'ConEtOH1':(-14,7),'ConEtOH2':(8,-9),'ConEtOH3':(7,5),'ConEtOH4':(-13,-12)},'C2':{'AntiSal1':(5,6),'AntiSal3':(8,-8),'AntiSal4':(-15,7),'AntiEtOH1':(-16,-2),'AntiEtOH2':(6,4),'AntiEtOH3':(-15,-7),'AntiEtOH4':(5,-10)},'S1':{'ConSal1':(5,6),'ConSal4':(-11,-10),'ConEtOH1':(-17,-10),'ConEtOH2':(6,-6),'ConEtOH3':(6,-6),'ConEtOH4':(2,7)}}
for i,c in enumerate(C):
 q=sample[sample.contrast==c]; a=ax[0,i];b=ax[1,i];lbl(a,'ABC'[i],-.18,1.09);lbl(b,'DEF'[i],-.18,1.09)
 a.set_title({'C1':'C1 · untreated','C2':'C2 · antibiotics','S1':'S1 · same chip'}[c],pad=8)
 for r in q.itertuples():
  marker='s' if r.chip=='S5X-334' else 'o';col=SAL if r.ethanol==0 else ETH
  a.scatter(r.PC1,r.PC2,s=32,marker=marker,c=col,edgecolor=ORANGE if marker=='s' else 'white',linewidth=1.15 if marker=='s' else .6,zorder=3)
  a.annotate(short(r.sample_id),(r.PC1,r.PC2),xytext=pcaoffs[c][r.sample_id],textcoords='offset points',fontsize=7.4,ha='center',va='center',arrowprops=dict(arrowstyle='-',color='#b9bfc3',lw=.4))
  b.scatter(r.assigned_count_sum/1e6,r.size_factor,s=32,marker=marker,c=col,edgecolor=ORANGE if marker=='s' else 'white',linewidth=1.1 if marker=='s' else .5,zorder=3)
  bo={'ConSal2':(-10,7),'ConSal1':(-9,6),'ConSal4':(5,8),'AntiSal1':(10,4),'AntiSal3':(-9,7),'AntiSal4':(9,-5),'AntiEtOH1':(7,7),'AntiEtOH2':(-8,7),'AntiEtOH3':(-9,-8),'AntiEtOH4':(5,-8),'ConEtOH1':(-9,9),'ConEtOH2':(6,6),'ConEtOH3':(7,-8),'ConEtOH4':(8,-7)}.get(r.sample_id,(5,6))
  b.annotate(short(r.sample_id),(r.assigned_count_sum/1e6,r.size_factor),xytext=bo,textcoords='offset points',fontsize=7.4,ha='center',va='center')
 a.set_xlim(-36,18);a.set_ylim(-14,14);a.set_xlabel(f"PC1 ({diag['diagnostics'][c]['PC1_pct']:.1f}%)");a.set_ylabel(f"PC2 ({diag['diagnostics'][c]['PC2_pct']:.1f}%)")
 a.axhline(0,color=LIGHT,lw=.6,zorder=0);a.axvline(0,color=LIGHT,lw=.6,zorder=0)
 b.set_xlim(.6,8.7);b.set_ylim(.18,1.92);b.set_xticks([2,4,6,8]);b.set_xlabel('Assigned counts (million)');b.set_ylabel('Size factor');b.grid(axis='y',alpha=.17)
 for w in [a,b]:w.tick_params(length=3)
f.legend(handles=[Line2D([],[],marker='o',linestyle='none',color=SAL,label='Saline (S)'),Line2D([],[],marker='o',linestyle='none',color=ETH,label='Ethanol (E)'),Line2D([],[],marker='s',linestyle='none',mfc=SAL,mec=ORANGE,label='Singleton chip (ConSal2)')],loc='lower center',bbox_to_anchor=(.5,.04),ncol=3,frameon=False,fontsize=8)
save(f,'Figure_2_Sample_heterogeneity_and_normalization')
# Figure 3: genome-wide descriptive MA + sensitivity, not interaction.
f,ax=plt.subplots(2,2,figsize=(7.25,6.65));f.subplots_adjust(left=.105,right=.975,bottom=.19,top=.94,wspace=.30,hspace=.39)
for i,c in enumerate(['C1','C2']):
 a=ax[0,i];lbl(a,'AB'[i]);d=full[c].dropna(subset=['baseMean','log2FC']);s=d.GW_BH<.05;na=d.GW_BH.isna();
 a.scatter(d.loc[na,'baseMean'],d.loc[na,'log2FC'],s=3,color='#dce2e7',alpha=.65,linewidth=0)
 a.scatter(d.loc[~s&~na,'baseMean'],d.loc[~s&~na,'log2FC'],s=3,color='#a3acb3',alpha=.55,linewidth=0)
 for sign,col in [(1,UP),(-1,DOWN)]:
  t=s&(np.sign(d.log2FC)==sign);a.scatter(d.loc[t,'baseMean'],d.loc[t,'log2FC'],s=6,color=col,alpha=.82,linewidth=0)
 a.axhline(0,lw=.75,color=INK);a.set_xscale('log');a.set_xlim(3,1e5);a.set_ylim(-4.7,4.7);a.set_xlabel('Mean normalized count');a.set_ylabel('Unshrunken log₂ fold change');a.set_title(f"{c}: {int(s.sum())} genome-wide discoveries",pad=7)
 a.text(.98,.96,f"{diag['diagnostics'][c]['GW_up']} up / {diag['diagnostics'][c]['GW_down']} down",transform=a.transAxes,ha='right',va='top',fontsize=8)
 a.grid(axis='y',alpha=.12)
a=ax[1,0];lbl(a,'C');d=sens.dropna(subset=['log2FC_C1','log2FC_S1']);s=d.GW_BH_C1<.05;b=d.GW_BH_S1<.05;assert (s&b).sum()==51 and (s&~b).sum()==640
for mask,col,sz,alpha in [(~s,'#adb6bd',3,.45),(s&~b,BLUE,7,.72),(s&b,TEAL,11,.94)]: a.scatter(d.loc[mask,'log2FC_C1'],d.loc[mask,'log2FC_S1'],color=col,s=sz,alpha=alpha,linewidth=0)
a.plot([-4.7,4.7],[-4.7,4.7],ls='--',color='#45505b',lw=.75);a.axvline(0,lw=.5,color=LIGHT);a.axhline(0,lw=.5,color=LIGHT);a.set(xlim=(-4.7,4.7),ylim=(-4.7,4.7),xlabel='C1 log₂ fold change',ylabel='S1 log₂ fold change');a.set_title('Same-chip sensitivity',pad=7);a.text(.04,.96,'n = 10,816 finite pairs\nr = 0.9443',transform=a.transAxes,va='top',fontsize=8.2)
a=ax[1,1];lbl(a,'D');a.axis('off');a.set_xlim(0,1);a.set_ylim(0,1);a.text(.5,.98,'Fate of the 691 C1 discoveries',ha='center',va='top',fontsize=9.2)
vals=[51,338,302]; cols=[TEAL,BLUE,'#aeb8bf'];x=.03
for v,col in zip(vals,cols):
 w=.94*v/691;a.add_patch(Rectangle((x,.68),w,.15,fc=col,ec='white',lw=.6));x+=w
for i,(v,col,t) in enumerate(zip(vals,cols,['Still genome-wide significant','Adjusted P available, not significant','Independent-filtered in S1'])):
 y=.53-i*.14;a.add_patch(Rectangle((.03,y-.025),.046,.05,fc=col,ec='none'));a.text(.10,y,t,fontsize=8.0,va='center');a.text(.98,y,str(v),ha='right',va='center',weight='bold',fontsize=9)
a.text(.03,.065,'691 / 691 retain their direction in S1.\nS1 shares six mice with C1.',fontsize=8.6,fontweight='bold',va='bottom')
f.legend(handles=[Line2D([],[],marker='o',linestyle='none',color=UP,label='GW significant, positive'),Line2D([],[],marker='o',linestyle='none',color=DOWN,label='GW significant, negative'),Line2D([],[],marker='o',linestyle='none',color='#a3acb3',label='Other finite effects')],loc='lower center',bbox_to_anchor=(.53,.065),ncol=3,frameon=False,fontsize=7.6,title='A–B: genome-wide FDR < 0.05',title_fontsize=8)
f.legend(handles=[Line2D([],[],marker='o',linestyle='none',color=BLUE,label='C1 significant only'),Line2D([],[],marker='o',linestyle='none',color=TEAL,label='C1 and S1 significant'),Line2D([],[],marker='o',linestyle='none',color='#adb6bd',label='Other finite effects')],loc='lower center',bbox_to_anchor=(.53,.006),ncol=3,frameon=False,fontsize=7.6,title='C: genome-wide FDR < 0.05',title_fontsize=8)
save(f,'Figure_3_Genomewide_responses_and_sensitivity')
# Figure 4: all 22 panel genes, actual interval endpoints. Distinguish NA statuses.
f,ax=plt.subplots(1,3,figsize=(7.25,7.75),sharey=True);f.subplots_adjust(left=.21,right=.98,top=.935,bottom=.16,wspace=.12)
order=panel[panel.contrast=='C1'].gene.tolist(); y=np.arange(22)[::-1]
for i,c in enumerate(C):
 a=ax[i];d=panel[panel.contrast==c].set_index('gene').loc[order];lbl(a,'ABC'[i],0,1.045)
 a.set_title({'C1':'C1 · untreated','C2':'C2 · antibiotics','S1':'S1 · same chip'}[c],pad=10)
 for j,r in enumerate(d.itertuples()):
  yy=y[j];
  if j in list(range(7))+list(range(12,19)):a.axhspan(yy-.5,yy+.5,color='#f4f6f8',zorder=0)
  if np.isfinite(r.log2FC):
   grade='GW' if r.GW_BH<.05 else ('Panel' if r.panel_BH<.05 else 'NS');col=GRADES[grade]
   a.hlines(yy,r.Wald95_lower,r.Wald95_upper,lw=1.15,color=col,zorder=2)
   a.scatter(r.log2FC,yy,s=35,marker='o' if grade=='GW' else ('D' if grade=='Panel' else 'o'),facecolor=col if grade!='NS' else 'white',edgecolor=col,lw=1.15,zorder=3)
   if pd.isna(r.GW_BH): a.text(4.0,yy,'IF',ha='right',va='center',fontsize=7.2,color=GREY)
  else: a.text(0,yy,'PF' if r.status=='PREFILTERED' else 'NA',ha='center',va='center',fontsize=8,color='#77838c',bbox=dict(fc='white',ec='none',pad=.5))
 a.axvline(0,color='#7e8a92',lw=.65,ls='--',zorder=1);a.set_xlim(-4.6,4.3);a.set_ylim(-.6,21.6);a.set_xticks([-4,-2,0,2,4]);a.set_yticks(y);a.set_yticklabels(order,fontstyle='italic');a.set_xlabel('log₂ fold change');a.tick_params(axis='y',length=0,labelleft=i==0);a.tick_params(axis='x',length=3);a.spines['left'].set_visible(False)
 for j in [6,11,18]:a.axhline(y[j]-.5,color='#aab4bc',lw=.6)
# group labels left outer margin
for lab,start,end in [('Calcium',0,6),('Natriuretic / GPCR',7,11),('Inflammation',12,18),('Proteostasis',19,21)]:
 ax[0].text(-.65,(y[start]+y[end])/2,lab,transform=ax[0].get_yaxis_transform(),rotation=90,ha='center',va='center',fontsize=7.7,color=INK,clip_on=False)
f.legend(handles=[Line2D([],[],marker='o',linestyle='none',color=TEAL,label='Genome-wide FDR < 0.05'),Line2D([],[],marker='D',linestyle='none',color=ORANGE,label='Panel-only FDR < 0.05'),Line2D([],[],marker='o',mfc='white',mec=GREY,linestyle='none',color=GREY,label='Not adjusted-significant')],loc='lower center',bbox_to_anchor=(.54,.042),ncol=2,frameon=False,fontsize=8)
f.text(.5,.018,'PF = prefiltered; NA = exact symbol unavailable; IF = genome-wide independent-filtered.',ha='center',fontsize=7.8)
save(f,'Figure_4_Prespecified_22_gene_effects')
# Figure 5: contextual coefficient heatmap (distinct contrasts), discrete descriptive / PBMC panel.
# Show a priori selected high-priority axes plus priority negative results; no post-hoc inferential family.
f=plt.figure(figsize=(7.25,5.95)); gs=f.add_gridspec(2,1,height_ratios=[3.5,1.05],left=.18,right=.98,top=.89,bottom=.10,hspace=.43);a=f.add_subplot(gs[0]);b=f.add_subplot(gs[1]);b.axis('off');lbl(a,'A',-.205,1.09)
sel=['RGS2','CCL2','NFKBIA','NPPB','NPPA','CALM1','CALM2','PLN','STUB1'];d=cross.set_index('human_gene').loc[sel]; cols=['GSE218604_log2FC_R8_R1_rounded','GSE125917_log2FC_R7_reported','C1_log2FC','C2_log2FC','S1_log2FC']; labels=['GSE218604\n5 weeks','GSE125917\n5 days','Mouse C1\n3 h','Mouse C2\n3 h','Mouse S1\n3 h','GSE195981\n24 h']
vals=d[cols].apply(pd.to_numeric,errors='coerce').to_numpy(); norm=TwoSlopeNorm(vmin=-3.5,vcenter=0,vmax=3.5); cmap=plt.get_cmap('RdBu_r')
for i,g in enumerate(sel):
 r=d.loc[g]
 for j,v in enumerate(vals[i]):
  if not np.isfinite(v): a.add_patch(Rectangle((j-.5,i-.5),1,1,fc='#f0f2f4',ec='white',lw=1));a.text(j,i,'—',ha='center',va='center',fontsize=9,color=GREY);continue
  if j==0: sig='**' if r.GSE218604_grade_R8_R1=='GW FDR+' else ('*' if r.GSE218604_grade_R8_R1=='22-panel FDR+' else '')
  elif j==1: sig='†' if r.GSE125917_source_adjusted_P_R7<.05 else ''
  else:
   cc=C[j-2];sig='**' if r[cc+'_GW_BH']<.05 else ('*' if r[cc+'_panel_BH']<.05 else '')
  co=cmap(norm(v));a.add_patch(Rectangle((j-.5,i-.5),1,1,fc=co,ec='white',lw=1));a.text(j,i,f'{v:+.2f}{sig}',ha='center',va='center',fontsize=8.2,color='white' if abs(v)>2.1 else '#17242e',fontweight='bold' if sig else 'normal')
 desc=r.GSE195981_observed_order_R8_R1
 tx='Lower' if 'lower' in desc else ('Higher' if 'higher' in desc else ('Overlap' if 'overlap' in desc else '—'))
 a.add_patch(Rectangle((4.5,i-.5),1.65,1,fc='#edf1f4',ec='white',lw=1));a.text(5.325,i,tx,ha='center',va='center',fontsize=8.4,color=INK if tx!='—' else GREY)
a.set_xlim(-.5,6.15);a.set_ylim(len(sel)-.5,-.5);a.set_xticks([0,1,2,3,4,5.325],labels=labels);a.xaxis.tick_top();a.set_yticks(np.arange(len(sel)),labels=[g+('‡' if g=='CCL2' else '') for g in sel]);a.tick_params(length=0,pad=5);[s.set_visible(False) for s in a.spines.values()];
# Color key positioned under heatmap, not over data
cax=f.add_axes([.20,.335,.33,.018]);cb=f.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal',ticks=[-3,0,3]);cb.set_label('Study-specific log₂ fold change',labelpad=2);cb.ax.tick_params(labelsize=7,length=2);cb.solids.set_rasterized(False)
f.text(.59,.341,'Ordinal library order only →',fontsize=8,color=GREY,ha='left',va='center')
lbl(b,'B',-.205,1.0);b.set_xlim(0,1);b.set_ylim(0,1)
b.text(0,.95,'Separate peripheral immune context (rhesus PBMCs)',weight='bold',fontsize=9.1,va='top');b.text(0,.66,'Resting: 0 of 35 evaluable tracked gene–contrast records at source FDR < 0.05.\nLPS: CALM1 and HSPA8 significant in the control drinking group only.\nNo paired tissue measurements or alcohol-by-LPS interaction test.',fontsize=8.3,va='top',linespacing=1.35)
f.text(.05,.057,'** Genome-wide FDR < 0.05; * panel-only FDR < 0.05; † source adjusted P < 0.05.',fontsize=7.6)
f.text(.05,.035,'— no estimate shown; ‡ historical CCL2 orthology is nonexclusive.',fontsize=7.6)
f.text(.05,.013,'Historical GSE218604 panel correction and orthology assignment remain provisional.',fontsize=7.6)
save(f,'Figure_5_Context_dependent_cardiac_and_PBMC_evidence')
(OUT/'Figure_Manifest_Metadata.json').write_text(json.dumps(figmeta,indent=2)+'\n')
print('FIGURE_SCOPE=NO_NEW_MODELS;FIVE_FIGURES',flush=True)
