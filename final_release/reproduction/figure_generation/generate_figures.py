from pathlib import Path
import argparse, shutil, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.ticker import PercentFormatter, MaxNLocator
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,required=True);ap.add_argument('--out',type=Path,default=Path(__file__).parent);a=ap.parse_args();S=a.source;O=a.out
for d in ['PNG','TIFF','Plot_Data','Windows_alternatives']: (O/d).mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'legend.frameon':False,'figure.facecolor':'white','savefig.facecolor':'white','axes.labelcolor':'#24364a','text.color':'#24364a','xtick.color':'#24364a','ytick.color':'#24364a','axes.edgecolor':'#6c7884','pdf.fonttype':42})
navy='#203B55'; teal='#007D80'; blue='#3977B8'; gold='#D49A36'; coral='#B95149'; gray='#798894'; pale='#E9F0F2'; violet='#7965A9'; black='#253747'
models=['group_median','RF_descriptors','read_across','qRASAR_ridge_crossfit']; ml=['Median baseline','Random forest','Read-across','q-RASAR-style ridge']; mc=[gray,blue,teal,violet]; runs=['baseline','primary_abstract','secondary_sensitivity']; rl=['Original (21)','Primary (22)','Secondary (24)']; rc=[navy,teal,gold]; groups=['study+connectivity','study+connectivity+scaffold']; gl=['Study + connectivity','Study + connectivity + scaffold']; R=S/'archived_source/results'; src=lambda r,n:pd.read_csv(R/r/n)
arch=pd.read_csv(S/'Archived_original21_metrics.csv'); win=pd.read_csv(S/'Windows_console_metrics.csv'); flow=pd.read_csv(S/'R6I_Dataset_Flow.csv'); disp=pd.read_csv(S/'R6I_Disposition_Counts.csv'); evidence=pd.read_csv(S/'R6H2_Evidence_Register.csv'); coverage=pd.read_csv(S/'archived_audit/R6I_Similarity_Coverage.csv'); pred=src('baseline','R6F_OOF_Predictions.csv'); stage=src('baseline','R6F_Pair_Staging.csv'); base=stage[stage.structure_complete.eq(True)&stage.Endpoint_Stratum.eq('EC50_REPORTED')].copy(); assert len(base)==21 and len(evidence)==18 and disp['count'].sum()==47

def save(fig,name,alt=False):
    target=O/'Windows_alternatives' if alt else O/'PNG'; tiff=O/'Windows_alternatives' if alt else O/'TIFF'
    fig.savefig(target/(name+'.png'),dpi=900,facecolor='white'); fig.savefig(tiff/(name+'.tiff'),dpi=900,facecolor='white',pil_kwargs={'compression':'tiff_lzw'});plt.close(fig)
def panel(ax,letter,title): ax.set_title(f'{letter}  {title}',loc='left',pad=9)
def grid(ax,axis='y'): ax.grid(axis=axis,color='#DCE3E8',lw=.6); ax.set_axisbelow(True)
def foot(fig,t): fig.text(.5,.025,t,ha='center',fontsize=7,color='#526471')
def box(ax,x,y,w,h,heading,sub,color=navy,fill='white',fs=10):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.012,rounding_size=0.018',linewidth=1.25,edgecolor=color,facecolor=fill))
    ax.text(x+w/2,y+h*.65,heading,ha='center',va='center',fontweight='bold',fontsize=fs,color=color)
    ax.text(x+w/2,y+h*.27,sub,ha='center',va='center',fontsize=8,color=black)
def arrow(ax,p,q,color=gray): ax.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=12,lw=1.2,color=color,shrinkA=1,shrinkB=1))
# Fig 1: precise branch flow, no suggestion censored points were trained.
fig,ax=plt.subplots(figsize=(7.6,5.4));ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off');fig.subplots_adjust(left=.035,right=.965,bottom=.10,top=.94)
ax.text(.02,.98,'Evidence-to-model workflow',fontsize=15,fontweight='bold',va='top',color=navy)
box(ax,.30,.78,.40,.13,'47 canonical pairs','40 exact  |  7 censored',navy,'#F1F5F7',12)
arrow(ax,(.5,.78),(.5,.71));box(ax,.30,.57,.40,.13,'29 point-test candidates','18 retained outside point testing',teal,'#EAF5F3',11)
arrow(ax,(.5,.57),(.5,.50));box(ax,.30,.36,.40,.13,'27 structure-complete','2 unresolved Bixafen product graphs',teal,'#EAF5F3',11)
arrow(ax,(.42,.36),(.26,.29));arrow(ax,(.58,.36),(.77,.29))
box(ax,.04,.155,.48,.12,'21 EC50 pairs','6 study/connectivity groups; 4 scaffold groups',navy,'#F1F5F7',11)
box(ax,.63,.155,.33,.12,'6 LC50 pairs','4 reported + 2 Yuan mortality; no fit',gray,'#F4F6F7',10)
arrow(ax,(.28,.155),(.28,.13));box(ax,.035,.012,.49,.11,'22 / 24 pairs','Primary / secondary sensitivity runs',teal,'#EAF5F3',10)
ax.text(.66,.07,'R6H.2: 18 screened → 0 new point pairs',ha='left',va='center',fontsize=8,color=coral,wrap=True)
# adjust right annotation within axis by wrapping
ax.texts[-1].set_text('R6H.2: 18 screened\n0 new point pairs'); ax.texts[-1].set_position((.67,.085))
foot(fig,'All modelling records are provisional; zero scientifically released labels.');save(fig,'Figure_01_Workflow')
# Fig 2
fig,axs=plt.subplots(1,2,figsize=(7.6,4.1),gridspec_kw={'width_ratios':[1.13,1]});fig.subplots_adjust(left=.24,right=.95,bottom=.16,top=.85,wspace=.9)
labels=['Point-test','Censored only','Endpoint ambiguous','Identity / numeric conflict','Excluded','Cross-assay only']; vals=disp['count'].to_numpy();ax=axs[0];y=np.arange(6);ax.barh(y,vals,color=[teal,gray,gold,coral,coral,gray],height=.62);ax.set_yticks(y,labels);ax.invert_yaxis();ax.set(xlim=(0,34),xlabel='Candidate pairs');grid(ax,'x');panel(ax,'a','Evidence disposition (n = 47)')
for i,v in enumerate(vals):ax.text(v+.45,i,str(v),va='center',fontweight='bold')
programs=base.Program_Block.value_counts(); names={'IWAFUNE_2011_PROGRAM':'Iwafune','LIN_2007_2008_SHARED_ASSAY':'Lin','OXATHIAPIPROLIN_PMRA':'Oxathiapiprolin','AN_2022':'An','CHENG_CHEN_DAI_2022_NANJING':'Cheng et al.','NEUWOEHNER_2007_TNT':'Neuwoehner'}
ax=axs[1]; y=np.arange(len(programs));ax.barh(y,programs.values,color=[gold]+[blue]*5,height=.62);ax.set_yticks(y,[names[i] for i in programs.index]);ax.invert_yaxis();ax.set(xlim=(0,12),xlabel='EC50 pairs');ax.xaxis.set_major_locator(MaxNLocator(integer=True));grid(ax,'x');panel(ax,'b','Study programs (n = 21)')
for i,v in enumerate(programs):ax.text(v+.15,i,str(v),va='center',fontweight='bold')
foot(fig,'Iwafune contributes 10 of 21 original EC50 pairs (47.6%).');save(fig,'Figure_02_Disposition_and_programs');programs.rename('count').to_csv(O/'Plot_Data/program_counts.csv')
# Fig 3: archive coherent main, Windows alternative
for d,alt,tag in [(arch,False,'Archived OOF run'),(win,True,'Windows console run; local OOF not yet audited')]:
 fig,axs=plt.subplots(1,2,figsize=(7.6,4.1),sharey=True);fig.subplots_adjust(left=.23,right=.98,bottom=.18,top=.79,wspace=.17)
 for ax,metric,l in zip(axs,['MAE','RMSE'],'ab'):
  panel(ax,l,metric);y=np.arange(4);w=.31
  for j,g in enumerate(groups):
   v=d[(d.run=='baseline')&(d.grouping==g)].set_index('model').loc[models,metric].values;ax.barh(y+(j-.5)*w,v,height=w*.88,color=[blue,teal][j],label=gl[j]);
   for k,x in enumerate(v):ax.text(x+.018,y[k]+(j-.5)*w,f'{x:.3f}',va='center',fontsize=7)
  ax.set(yticks=y,yticklabels=ml,xlim=(0,1.18),xlabel='Error (log₁₀ molar ratio)');ax.invert_yaxis() if ax is axs[0] else None;grid(ax,'x')
 fig.legend(*axs[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.55,.97),ncol=2);foot(fig,f'{tag} • original 21 pairs • lower is better');save(fig,'Figure_03_Model_performance'+('_Windows' if alt else ''),alt)
# Fig 4: expansion slope graphs, four panels, identical cohort
for d,alt,tag in [(arch,False,'Archived OOF run'),(win,True,'Windows console run; local OOF not yet audited')]:
 fig,axs=plt.subplots(2,2,figsize=(7.6,5.8),sharex=True);fig.subplots_adjust(left=.10,right=.94,bottom=.15,top=.85,wspace=.30,hspace=.48)
 for i,g in enumerate(groups):
  for j,metric in enumerate(['MAE','RMSE']):
   ax=axs[i,j];panel(ax,'abcd'[i*2+j],f'{metric} | '+('study + connectivity' if i==0 else 'with scaffold grouping'))
   for model,c,label,marker in zip(models,mc,ml,['o','s','D','^']):
    v=d[(d.grouping==g)&(d.model==model)].set_index('run').loc[runs,metric].values;ax.plot(range(3),v,'-',marker=marker,color=c,lw=1.6,ms=5,label=label)
   ax.set_xticks(range(3),['Original\n21','Primary\n22','Secondary\n24']);ax.set_xlim(-.22,2.25);ax.set_ylim((.5,1.22));ax.set_ylabel('Error (log₁₀ ratio)');grid(ax)
 fig.legend(*axs[0,0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.52,.97),ncol=2);foot(fig,f'{tag} • all scores evaluated on original 21 pairs; training folds may differ');save(fig,'Figure_04_Expansion_sensitivity'+('_Windows' if alt else ''),alt)
# Fig 5: exact original cohort held-out similarities, empirical coverage
allp=[];ids=set(base.Candidate_ID)
for r in runs:
 p=src(r,'R6F_OOF_Predictions.csv');p=p[(p.scenario=='EC50_REPORTED_all_molar')&(p.model=='group_median')&p.candidate_id.isin(ids)].copy();p['run']=r;allp.append(p)
sims=pd.concat(allp);assert len(sims)==126;sims[['run','grouping','candidate_id','max_pair_similarity']].to_csv(O/'Plot_Data/held_out_similarities.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(7.6,4.15));fig.subplots_adjust(left=.11,right=.96,bottom=.25,top=.88,wspace=.39)
ax=axs[0];panel(ax,'a','Held-out similarity distributions');rng=np.random.default_rng(24)
for j,r in enumerate(runs):
 for k,g in enumerate(groups):
  v=sims[(sims.run==r)&(sims.grouping==g)].max_pair_similarity.to_numpy(); x=j+(-.17 if k==0 else .17);ax.scatter(x+rng.uniform(-.085,.085,len(v)),v,s=14,color=[blue,teal][k],alpha=.75,edgecolors='none');ax.plot([x-.10,x+.10],[v.mean()]*2,color=navy,lw=2.0)
ax.axhline(.5,color=coral,ls='--',lw=1.25);ax.text(2.25,.51,'0.50 cutoff',ha='right',fontsize=8,color=coral);ax.set(xticks=range(3),xticklabels=rl,ylabel='Maximum held-out pair similarity',ylim=(0,.56),xlim=(-.5,2.5));grid(ax);ax.scatter([],[],color=blue,label='Study + connectivity');ax.scatter([],[],color=teal,label='With scaffold');ax.legend(loc='upper left',bbox_to_anchor=(-.08,-.18),fontsize=7,ncol=1)
ax=axs[1];panel(ax,'b','Diagnostic coverage curves')
for r,c,label in zip(runs,rc,rl):
 v=coverage[(coverage.run==r)&(coverage.grouping==groups[0])];ax.plot(v.threshold,v.fraction_retained,color=c,marker='o',lw=1.8,label=label)
v=coverage[(coverage.run=='baseline')&(coverage.grouping==groups[1])];ax.plot(v.threshold,v.fraction_retained,color=violet,ls='--',marker='s',label='All scaffold runs');ax.axvline(.5,color=coral,ls=':',lw=1.2);ax.set(xlabel='Diagnostic similarity threshold',ylabel='Original pairs retained',ylim=(-.035,1.05),xlim=(.08,.52));ax.yaxis.set_major_formatter(PercentFormatter(1));ax.legend(loc='upper right',fontsize=7);grid(ax)
foot(fig,'Archived OOF similarities • 0/21 at ≥0.50 for every run and split • cutoff is heuristic, not calibrated.');save(fig,'Figure_05_Applicability_domain')
# Fig 6: two selected OOF models, archive exact data, no mixing
sel=[];fig,axs=plt.subplots(1,2,figsize=(7.6,4.1),sharex=True,sharey=True);fig.subplots_adjust(left=.12,right=.97,bottom=.16,top=.84,wspace=.20)
for ax,g,m,t,l in zip(axs,groups,['read_across','qRASAR_ridge_crossfit'],['Read-across | study split','q-RASAR ridge | scaffold split'],'ab'):
 p=pred[(pred.scenario=='EC50_REPORTED_all_molar')&(pred.grouping==g)&(pred.model==m)].merge(base[['Candidate_ID','Program_Block']],left_on='candidate_id',right_on='Candidate_ID');sel.append(p);panel(ax,l,t); lim=[min(p.observed.min(),p.predicted.min(),-2.0)-.15,max(p.observed.max(),p.predicted.max(),2.0)+.15];ax.plot([-3,4],[-3,4],ls='--',color=gray,lw=1.2);ax.axhline(0,color='#DCE3E8',lw=.7);ax.axvline(0,color='#DCE3E8',lw=.7)
 for program,c,mark in zip(programs.index,[gold,teal,blue,violet,coral,gray],['o','s','^','D','P','X']):
  v=p[p.Program_Block==program];ax.scatter(v.observed,v.predicted,c=c,marker=mark,s=33,edgecolor='white',lw=.5,label=names[program],zorder=3)
 e=p.predicted-p.observed;ax.text(.04,.96,f'MAE {abs(e).mean():.3f}\nRMSE {np.sqrt((e**2).mean()):.3f}',transform=ax.transAxes,va='top',fontsize=8,bbox=dict(facecolor='white',edgecolor='none',alpha=.92,pad=3));ax.set_xlabel('Observed log₁₀ molar ratio');ax.set_aspect('equal',adjustable='box');grid(ax)
allv=pd.concat(sel);lo=min(allv.observed.min(),allv.predicted.min(),-2)-.2;hi=max(allv.observed.max(),allv.predicted.max(),2)+.2;axs[0].set(xlim=(lo,hi),ylim=(lo,hi),ylabel='Predicted log₁₀ molar ratio');fig.legend(*axs[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.53,.99),ncol=3,fontsize=7);foot(fig,'Archived out-of-fold predictions, n = 21 per panel. Dashed line: identity.');save(fig,'Figure_06_Observed_vs_predicted');allv.to_csv(O/'Plot_Data/selected_OOF_predictions.csv',index=False)
# Fig 7: descriptive PCA using archived 28 pair features (9+9+9+1); fit scaler and PCA on base, project additions only
r='secondary_sensitivity';p=src(r,'R6F_Pair_Staging.csv');p=p[p.structure_complete.eq(True)&p.Endpoint_Stratum.eq('EC50_REPORTED')].copy();reg=src(r,'R6F_Structure_Registry.csv').set_index('chemical');feat=['MW','logP','TPSA','HBD','HBA','RotB','RingCount','FractionCSP3','FormalCharge'];X=[]
for row in p.itertuples():
 u=reg.loc[row.Parent,feat].to_numpy(float);v=reg.loc[row.Product_or_Material,feat].to_numpy(float);X.append(np.r_[u,v,v-u,row.within_pair_tanimoto])
X=np.array(X);mask=p.Candidate_ID.isin(ids).to_numpy();assert mask.sum()==21 and len(p)==24;sc=StandardScaler().fit(X[mask]);Z=sc.transform(X);pc=PCA(n_components=2).fit(Z[mask]);z=pc.transform(Z);p['PC1']=z[:,0];p['PC2']=z[:,1];p['cohort']=np.where(mask,'Original',np.where(p.Candidate_ID.eq('R6H-G96-01'),'Primary','Secondary'));p[['Candidate_ID','Parent','Product_or_Material','Program_Block','cohort','PC1','PC2']].to_csv(O/'Plot_Data/pair_PCA_coordinates.csv',index=False)
cols=[f'{s}_{f}' for s in ['parent','product','difference'] for f in feat]+['within_pair_tanimoto'];pd.DataFrame(X,columns=cols).assign(Candidate_ID=p.Candidate_ID.to_numpy()).to_csv(O/'Plot_Data/pair_descriptor_matrix.csv',index=False);pd.DataFrame(pc.components_.T,index=cols,columns=['PC1','PC2']).to_csv(O/'Plot_Data/PCA_loadings.csv')
fig,axs=plt.subplots(1,2,figsize=(7.6,5.1),gridspec_kw={'width_ratios':[1.35,1]});fig.subplots_adjust(left=.105,right=.96,bottom=.30,top=.88,wspace=.55)
ax=axs[0];panel(ax,'a','Pair-descriptor space');ax.axhline(0,color='#DCE3E8',lw=.7);ax.axvline(0,color='#DCE3E8',lw=.7)
for program,c,mark in zip(programs.index,[gold,teal,blue,violet,coral,gray],['o','s','^','D','P','X']):
 v=p[(p.cohort=='Original')&(p.Program_Block==program)];ax.scatter(v.PC1,v.PC2,s=42,c=c,marker=mark,label=names[program],edgecolors='white',lw=.5)
for name,c,marker in [('Primary',navy,'*'),('Secondary',coral,'*')]:
 v=p[p.cohort==name];ax.scatter(v.PC1,v.PC2,s=95,c=c,marker=marker,label=name+' addition',edgecolors='white',lw=.5,zorder=4)
ax.set(xlabel=f'PC1 ({pc.explained_variance_ratio_[0]*100:.1f}%)',ylabel=f'PC2 ({pc.explained_variance_ratio_[1]*100:.1f}%)');grid(ax);ax.legend(loc='upper left',bbox_to_anchor=(-.08,-.20),ncol=2,fontsize=7,columnspacing=.8,handletextpad=.4)
ax=axs[1];panel(ax,'b','Within-pair similarity'); order=base.sort_values('within_pair_tanimoto').reset_index(drop=True);ax.scatter(order.within_pair_tanimoto,np.arange(len(order)),c=[dict(zip(programs.index,[gold,teal,blue,violet,coral,gray]))[x] for x in order.Program_Block],s=21);ax.hlines(np.arange(len(order)),0,order.within_pair_tanimoto,color='#D6DFE5',lw=.8,zorder=0);ax.set(xlim=(0,1.03),xlabel='Parent–product Tanimoto',ylabel='Original pairs (ranked)',yticks=[0,4,9,14,20],yticklabels=[1,5,10,15,21]);grid(ax,'x');foot(fig,'Descriptive PCA only: standardized on original 21 pairs; three additions projected.');save(fig,'Figure_07_Chemical_space')
# Fig 8: dispositions per family + candidate similarity
fig,axs=plt.subplots(1,2,figsize=(7.6,5.0),gridspec_kw={'width_ratios':[1.15,1]});fig.subplots_adjust(left=.16,right=.94,bottom=.34,top=.86,wspace=.55)
ax=axs[0];panel(ax,'a','Focused expansion (n = 18)');ct=pd.crosstab(evidence.family,evidence.disposition).reindex(['Carbamate','Diamide','Triazole','Pyrethroid']);dcols=['CENSORED_PRIMARY','CENSORED_CROSS_STUDY','CENSORED_STEREO','CROSS_STUDY_ONLY','STEREO_REPRESENTATION_HOLD'];dc=[blue,gray,violet,gold,coral];dl=['Censored primary','Censored cross-study','Censored stereo','Exact cross-study','Stereo HOLD'];left=np.zeros(len(ct));y=np.arange(len(ct))
for k,c,l in zip(dcols,dc,dl):
 v=ct.get(k,pd.Series(0,index=ct.index)).values;ax.barh(y,v,left=left,color=c,height=.58,label=l); 
 for i,n in enumerate(v):
  if n:ax.text(left[i]+n/2,i,str(n),ha='center',va='center',color='white' if c!=gold else navy,fontweight='bold',fontsize=8)
 left+=v
ax.set(yticks=y,yticklabels=ct.index,xlabel='Screened comparisons',xlim=(0,8));ax.invert_yaxis();grid(ax,'x');ax.legend(loc='upper left',bbox_to_anchor=(-.07,-.26),ncol=1,fontsize=7,handlelength=1.2,columnspacing=1)
ax=axs[1];panel(ax,'b','Aldicarb pair similarity');nd=pd.read_csv(S/'R6H2_Neighbour_Summary.csv');x=np.arange(3);w=.28
for j,cid in enumerate(['ALD-1','ALD-2']):
 v=nd[nd.candidate_id==cid].set_index('run').loc[runs].max_pair_similarity;ax.bar(x+(j-.5)*w,v,width=w,color=[blue,teal][j],label=['Sulfoxide','Sulfone'][j]);
ax.axhline(.5,color=coral,ls='--',lw=1.2);ax.text(2.35,.51,'0.50 cutoff',ha='right',color=coral,fontsize=8);ax.set(xticks=x,xticklabels=['21','22','24'],xlabel='Reference cohort size',ylabel='Maximum pair similarity',ylim=(0,.57));grid(ax);ax.legend(loc='upper right',bbox_to_anchor=(1,-.31),ncol=1,fontsize=7);ax.text(.5,.64,'0 new eligible point pairs',transform=ax.transAxes,ha='center',fontweight='bold',color=coral,fontsize=9)
foot(fig,'13 censored + 4 exact cross-study + 1 stereochemical HOLD; no new model fits.');save(fig,'Figure_08_Focused_expansion');ct.to_csv(O/'Plot_Data/focused_expansion_disposition.csv')
for f in ['R6I_Dataset_Flow.csv','R6I_Disposition_Counts.csv','Archived_original21_metrics.csv','Windows_console_metrics.csv','R6H2_Evidence_Register.csv','R6H2_Neighbour_Summary.csv']:
 shutil.copy2(S/f,O/'Plot_Data'/f)
shutil.copy2(S/'archived_audit/R6I_Similarity_Coverage.csv',O/'Plot_Data/R6I_Similarity_Coverage.csv')
print('Completed all 8 main figures + 2 Windows alternatives.')
