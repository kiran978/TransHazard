from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from PIL import Image
p=Path(__file__).resolve().parent
E=pd.read_csv(p/'R6H2_Evidence_Register.csv'); N=pd.read_csv(p/'R6H2_Neighbour_Summary.csv')
assert len(E)==18 and E.added_to_model.eq('NO').all()
cols=['CENSORED_PRIMARY','CENSORED_CROSS_STUDY','CENSORED_STEREO','CROSS_STUDY_ONLY','STEREO_REPRESENTATION_HOLD']
labels=['Censored — primary','Censored — cross-study','Censored — stereochemical','Exact — cross-study','Stereochemical review']
colors=['#3977B8','#798894','#7965A9','#D49A36','#385A70']
ct=pd.crosstab(E.family,E.disposition).reindex(['Carbamate','Diamide','Triazole','Pyrethroid']).reindex(columns=cols,fill_value=0)
assert ct.sum().tolist()==[8,3,2,4,1]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':11,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'legend.fontsize':8,'legend.frameon':False,'figure.facecolor':'white','savefig.facecolor':'white','axes.labelcolor':'#24364a','text.color':'#24364a','xtick.color':'#24364a','ytick.color':'#24364a','axes.edgecolor':'#6c7884'})
fig,axs=plt.subplots(1,2,figsize=(7.6,5),gridspec_kw={'width_ratios':[1.13,1]}); fig.subplots_adjust(left=.155,right=.96,bottom=.35,top=.87,wspace=.54)
a,b=axs
a.set_title('a  Evidence qualification',loc='left',pad=12)
y=np.arange(len(ct)); left=np.zeros(len(ct))
for k,c,l in zip(cols,colors,labels):
    v=ct[k].values; a.barh(y,v,left=left,color=c,height=.60,label=l)
    for i,n in enumerate(v):
        if n: a.text(left[i]+n/2,i,str(n),ha='center',va='center',color='#203B55' if c==colors[3] else 'white',fontweight='bold',fontsize=8.5)
    left+=v
for i,n in enumerate(left): a.text(n+.13,i,f'n = {int(n)}',va='center',fontsize=8,color='#526471')
a.set(yticks=y,yticklabels=ct.index,xlabel='Screened comparisons',xlim=(0,8.5));a.invert_yaxis();a.xaxis.set_major_locator(MultipleLocator(2));a.grid(axis='x',color='#DCE3E8',lw=.6);a.set_axisbelow(True)
a.legend(loc='upper left',bbox_to_anchor=(-.03,-.20),ncol=1,fontsize=7.5,handlelength=1.2,labelspacing=.43)
b.set_title('b  Aldicarb neighbourhoods',loc='left',pad=12)
runs=['baseline','primary_abstract','secondary_sensitivity']; x=np.arange(3);w=.29
for j,(cid,label,c) in enumerate(zip(['ALD-1','ALD-2'],['Aldicarb sulfoxide','Aldicarb sulfone'],['#3977B8','#007D80'])):
    v=N[N.candidate_id.eq(cid)].set_index('run').loc[runs].max_pair_similarity.to_numpy(); assert len(v)==3
    b.bar(x+(j-.5)*w,v,width=w,color=c,label=label)
    if j==0:
        other=N[N.candidate_id.eq('ALD-2')].set_index('run').loc[runs].max_pair_similarity.to_numpy(); assert np.allclose(v,other)
        for xx,vv in zip(x,v): b.text(xx,vv+.018,f'{vv:.3f}',ha='center',va='bottom',fontsize=8.5)
b.axhline(.5,color='#6c7884',ls='--',lw=1.2);b.text(2.42,.512,'0.50 diagnostic threshold',ha='right',va='bottom',color='#526471',fontsize=7.5)
b.set(xticks=x,xticklabels=['21','22','24'],xlabel='Reference cohort size (pairs)',ylabel='Maximum pair similarity',ylim=(0,.57),xlim=(-.49,2.49)); b.yaxis.set_major_locator(MultipleLocator(.1));b.grid(axis='y',color='#DCE3E8',lw=.6);b.set_axisbelow(True)
b.legend(loc='upper left',bbox_to_anchor=(-.01,-.20),fontsize=7.5,handlelength=1.2)
fig.text(.155,.035,'18 comparisons screened; no new matched point-regression labels added.',ha='left',fontsize=7.5,color='#526471')
fig.savefig(p/'Figure_08_Revised.png',dpi=900,facecolor='white');fig.savefig(p/'Figure_08_Revised.tiff',dpi=900,facecolor='white',pil_kwargs={'compression':'tiff_lzw'});plt.close(fig)
im=Image.open(p/'Figure_08_Revised.png');im.thumbnail((1400,950));im.save(p/'Figure_08_Preview.png')
