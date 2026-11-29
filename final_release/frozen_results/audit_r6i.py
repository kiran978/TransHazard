"""Read-only verification of R6H outputs. No models fitted, no source files modified."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
RUNS={'baseline':21,'primary_abstract':22,'secondary_sensitivity':24}
MODELS={'group_median','RF_descriptors','read_across','qRASAR_ridge_crossfit'}
KEYS=['scenario','grouping','model']
COLS=['run','grouping','model','cohort']
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def close(a,b): return np.allclose(a,b,rtol=1e-8,atol=1e-9)
def check(source,out,windows=False):
    source=source.resolve();out=out.resolve();assert out!=source and source not in out.parents, 'Separate output directory required'
    out.mkdir(parents=True,exist_ok=True)
    hashes={}; metrics=[]; splits=[]; comp=[]; cov=[]; env={}; original=None; original_targets=None; counts={}
    for run,n in RUNS.items():
        d=source/'results'/run
        names=['R6F_OOF_Predictions.csv','R6F_Model_Metrics.csv','R6F_Split_Audit.csv','R6F_Pair_Staging.csv','R6F_Structure_Registry.csv','R6F_STATUS.json','R6C_Canonical_47_Exploratory_Register.csv','run_model_test.py']
        for name in names: hashes[str((d/name).relative_to(source))]=sha(d/name)
        f,m,z,staging,reg=[pd.read_csv(d/name) for name in names[:5]]
        status=json.loads((d/names[5]).read_text()); env[run]={k:status[k] for k in ['rdkit','sklearn']}
        canon=pd.read_csv(d/names[6]); assert len(canon)==47 and canon.Candidate_ID.is_unique and canon.ML_Label_Approved.eq('NO').all()
        assert status['approved_labels']==0 and status['mode']=='EXPLORATORY_NOT_VALIDATED' and status['endpoint_counts']['EC50_REPORTED']==n
        assert staging.Candidate_ID.is_unique and reg.chemical.is_unique and staging.scientific_release.eq('NO').all()
        assert not f.duplicated(KEYS+['candidate_id']).any() and not z.duplicated(['scenario','grouping','test_id']).any()
        assert np.isfinite(f[['observed','predicted','max_pair_similarity']]).all().all() and f.max_pair_similarity.between(0,1).all()
        dp=staging.set_index('Candidate_ID');rr=reg.set_index('chemical')
        def tokens(ids,strict):
            result=set()
            for i in ids:
                row=dp.loc[i];result.add('study:'+row.Leakage_Group)
                for chem in [row.Parent,row.Product_or_Material]:
                    a=rr.loc[chem];result.add('key:'+a.InChIKey.split('-')[0])
                    if strict and pd.notna(a.scaffold) and a.scaffold: result.add('scaffold:'+a.scaffold)
            return result
        for (scenario,grouping),s in z.groupby(['scenario','grouping']):
            q=f[(f.scenario==scenario)&(f.grouping==grouping)];ids=set(s.test_id)
            assert set(q.candidate_id)==ids and set(q.model)==MODELS and len(q)==4*len(ids)
            for group,g in s.groupby('group'):
                te=set(g.test_id);tr=ids-te;assert not tokens(te,grouping.endswith('+scaffold'))&tokens(tr,grouping.endswith('+scaffold'))
                for row in g.itertuples():
                    assert set(row.train_ids.split(';'))==tr and set(row.neighbor_ids.split(';'))<=tr
                    a=q[q.candidate_id.eq(row.test_id)];assert len(a)==4 and a.held_out_group.eq(group).all()
                    assert close(a.observed,float(dp.loc[row.test_id,row.target])) and close(a.max_pair_similarity,row.max_pair_similarity)
            splits.append(dict(run=run,scenario=scenario,grouping=grouping,n_pairs=len(ids),n_groups=s.group.nunique(),outer_split='PASS',neighbor_membership='PASS'))
        def stats(g):
            e=g.predicted-g.observed
            return dict(n_pairs=len(g),n_groups=g.held_out_group.nunique(),MAE=abs(e).mean(),RMSE=np.sqrt((e**2).mean()),group_macro_MAE=g.assign(err=abs(e)).groupby('held_out_group').err.mean().mean(),mean_max_similarity=g.max_pair_similarity.mean(),fraction_similarity_ge_0_5=g.max_pair_similarity.ge(.5).mean())
        calc=pd.DataFrame([dict(zip(KEYS,k),**stats(g)) for k,g in f.groupby(KEYS)])
        saved=m[m.status.eq('TESTED_NOT_VALIDATED')];j=calc.merge(saved,on=KEYS,suffixes=('_calc','_saved'),validate='one_to_one');assert len(j)==len(calc)==len(saved)
        for c in ['n_pairs','n_groups','MAE','RMSE','group_macro_MAE','mean_max_similarity','fraction_similarity_ge_0_5']: assert close(j[c+'_calc'],j[c+'_saved']), (run,c)
        metrics.append(calc.assign(run=run));counts[run]=dict(prediction_rows=len(f),split_rows=len(z),metric_rows=len(calc),EC50_pairs=n)
        primary=f[f.scenario.eq('EC50_REPORTED_all_molar')]
        assert len(set(primary.candidate_id))==n
        if original is None:
            original=set(primary.candidate_id); original_targets=primary.groupby('candidate_id')['observed'].first().sort_index()
        for (grouping,model),g in primary.groupby(['grouping','model']):
            assert len(g)==n and not g.candidate_id.duplicated().any()
            sub=g[g.candidate_id.isin(original)];assert set(sub.candidate_id)==original and close(sub.set_index('candidate_id').observed.sort_index(),original_targets)
            for cohort,h in [('all',g),('original_21',sub),('new_only',g[~g.candidate_id.isin(original)])]:
                if h.empty:continue
                a=stats(h);comp.append(dict(run=run,grouping=grouping,model=model,cohort=cohort,n=len(h),MAE=a['MAE'],RMSE=a['RMSE'],group_macro_MAE=a['group_macro_MAE'],mean_max_similarity=a['mean_max_similarity'],max_similarity=h.max_pair_similarity.max(),fraction_ge_0_5=a['fraction_similarity_ge_0_5']))
                if model=='read_across' and cohort=='original_21':
                    for threshold in [.1,.2,.3,.4,.5]: cov.append(dict(run=run,grouping=grouping,threshold=threshold,n_pairs=len(h),n_retained=int(h.max_pair_similarity.ge(threshold).sum()),fraction_retained=h.max_pair_similarity.ge(threshold).mean()))
    c=pd.DataFrame(comp);saved_path=source/'results'/'fixed_cohort_comparison.csv';hashes[str(saved_path.relative_to(source))]=sha(saved_path)
    saved=pd.read_csv(saved_path);j=c.merge(saved,on=COLS,suffixes=('_calc','_saved'),validate='one_to_one');assert len(j)==len(c)==len(saved)
    for k in ['n','MAE','RMSE','group_macro_MAE','mean_max_similarity','max_similarity','fraction_ge_0_5']:assert close(j[k+'_calc'],j[k+'_saved']),k
    if windows:
        expected=pd.read_csv(P/'Windows_console_metrics.csv');j=c.merge(expected,on=COLS,suffixes=('_calc','_console'),validate='one_to_one');assert len(j)==len(expected)==24
        for k in ['MAE','RMSE']:assert close(j[k+'_calc'],j[k+'_console']),('Windows console mismatch',k)
    for name,h in hashes.items():assert sha(source/name)==h
    c.to_csv(out/'R6I_Fixed_Cohort_Recomputed.csv',index=False);pd.concat(metrics).to_csv(out/'R6I_All_Metrics_Recomputed.csv',index=False);pd.DataFrame(splits).to_csv(out/'R6I_Split_Checks.csv',index=False);pd.DataFrame(cov).to_csv(out/'R6I_Similarity_Coverage.csv',index=False)
    (out/'R6I_Source_SHA256.json').write_text(json.dumps(hashes,indent=2))
    report=dict(stage='R6I',mode='EXPLORATORY_NOT_VALIDATED',checks='PASS',windows_console_verified=windows,approved_labels=0,models_retrained=False,new_records=0,run_counts=counts,source_versions=env,fixed_cohort_rows=len(c),original_cohort_metric_rows=int(c.cohort.eq('original_21').sum()),all_similarity_ge_0_5_original_cohort=bool(c[c.cohort.eq('original_21')].fraction_ge_0_5.gt(0).any()),prospective_use='NOT_ESTABLISHED')
    (out/'R6I_STATUS.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--check-windows-console',action='store_true');a=p.parse_args();check(a.source,a.out,a.check_windows_console)
