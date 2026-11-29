from pathlib import Path
import shutil, subprocess, sys, hashlib, json, math
import pandas as pd
import numpy as np
P=Path(__file__).resolve().parent
src=P/'frozen_inputs'
base=pd.read_csv(src/'R6C_Point_Test_Subset.csv')
canon=pd.read_csv(src/'R6C_Canonical_47_Exploratory_Register.csv')
new=pd.read_csv(P/'new_evidence.csv')
graph=pd.read_csv(P/'new_graphs.csv')
assert not set(new.Candidate_ID)&set(canon.Candidate_ID)
assert len(base)==29 and len(canon)==47
out=P/'results';out.mkdir(exist_ok=True)
for name,tiers in [('baseline',[]),('primary_abstract',['PRIMARY_ABSTRACT']),('secondary_sensitivity',['PRIMARY_ABSTRACT','SECONDARY_REGULATORY'])]:
    d=out/name;d.mkdir(exist_ok=True)
    for f in src.iterdir():
        if f.is_file(): shutil.copy2(f,d/f.name)
    subset=new[new.tier.isin(tiers)]
    rows=[]
    for r in subset.itertuples():
        row={k:None for k in base.columns}
        row.update(Candidate_ID=r.Candidate_ID,Origin_Phase='R6H_EXPANSION',Parent=r.Parent,Product_or_Material=r.Product_or_Material,Program_Block=r.group,Leakage_Group=r.group,Data_Kind='REPORTED_EXACT_PAIR',Parent_Reported_Value=r.parent_mg_L,Product_Reported_Value_or_Bound=r.product_mg_L,Reported_Unit='mg/L (converted from ug/L)',Species='Daphnia magna',Duration_h=48,Author_Endpoint='EC50',Pairing_Design='SAME_PUBLICATION',Source_Tier=r.tier,Source_URL=r.source,Outstanding_Primary_Gate=r.limitation,Phase7M_Status='NEW_PROVISIONAL_NOT_REVIEWED',Independent_Approval='NO',ML_Label_Approved='NO',Scientific_Approval='NO',Use='EXPLORATORY_NOT_VALIDATED',Endpoint_Stratum='EC50_REPORTED',Normalized_Unit='mg/L',Parent_Normalized=r.parent_mg_L,Product_Normalized_Point_or_Bound=r.product_mg_L,Product_Relation='=',Reported_Ratio_Basis='MASS',Reported_LogPotency_Point=math.log10(r.parent_mg_L/r.product_mg_L),Exploratory_Disposition='POINT_TEST',Exploratory_Reason=r.limitation)
        rows.append(row)
    data=pd.concat([base,pd.DataFrame(rows)],ignore_index=True) if rows else base.copy()
    data.to_csv(d/'R6C_Point_Test_Subset.csv',index=False)
    names=set(subset.Parent)|set(subset.Product_or_Material)
    extras=[tuple(x) for x in graph.loc[graph.chemical.isin(names),['chemical','smiles','source','origin']].itertuples(index=False,name=None)]
    script=(src/'run_model_test.py').read_text()
    marker='for e in extras: add(*e)'
    assert script.count(marker)==1
    script=script.replace(marker,'extras.extend('+repr(extras)+')\n'+marker)
    (d/'run_model_test.py').write_text(script)
    with (d/'console.txt').open('w') as log: subprocess.run([sys.executable,str(d/'run_model_test.py')],stdout=log,stderr=subprocess.STDOUT,check=True)
# Compare on full new cohort and fixed original 21 IDs (same algorithm, new grouped training sets; group membership may change).
old=pd.read_csv(out/'baseline'/'R6F_OOF_Predictions.csv'); old=old[old.scenario.eq('EC50_REPORTED_all_molar')]; oldids=set(old.candidate_id)
assert len(oldids)==21
allmetrics=[]; compare=[]; coverage=[]
for name in ['baseline','primary_abstract','secondary_sensitivity']:
    d=out/name; m=pd.read_csv(d/'R6F_Model_Metrics.csv'); m.insert(0,'run',name);allmetrics.append(m)
    p=pd.read_csv(d/'R6F_OOF_Predictions.csv');p=p[p.scenario.eq('EC50_REPORTED_all_molar')]
    for (grouping,model),f in p.groupby(['grouping','model']):
        b=old[(old.grouping==grouping)&(old.model==model)]
        for cohort,g in [('all',f),('original_21',f[f.candidate_id.isin(oldids)]),('new_only',f[~f.candidate_id.isin(oldids)])]:
            if g.empty: continue
            assert not g.candidate_id.duplicated().any()
            if cohort=='original_21':
                assert set(g.candidate_id)==oldids
                joined=g.merge(b,on='candidate_id');assert np.allclose(joined.observed_x,joined.observed_y)
            e=g.predicted-g.observed
            compare.append(dict(run=name,grouping=grouping,model=model,cohort=cohort,n=len(g),MAE=abs(e).mean(),RMSE=np.sqrt((e**2).mean()),group_macro_MAE=g.assign(err=abs(e)).groupby('held_out_group').err.mean().mean(),mean_max_similarity=g.max_pair_similarity.mean(),max_similarity=g.max_pair_similarity.max(),fraction_ge_0_5=(g.max_pair_similarity>=.5).mean()))
    s=p[p.model.eq('read_across')];coverage.append(s[['grouping','candidate_id','held_out_group','max_pair_similarity']].assign(run=name))
pd.concat(allmetrics).to_csv(out/'all_model_metrics.csv',index=False)
pd.DataFrame(compare).to_csv(out/'fixed_cohort_comparison.csv',index=False)
pd.concat(coverage).to_csv(out/'pair_similarity.csv',index=False)
print(pd.DataFrame(compare).query("cohort == 'original_21' and grouping == 'study+connectivity'").to_string(index=False))
