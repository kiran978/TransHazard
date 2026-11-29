"""Read-only structural screen. No toxicity values enter this program; no fitting."""
from pathlib import Path
import pandas as pd, json, hashlib
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator
P=Path(__file__).resolve().parent
reg=pd.read_csv(P/'frozen_structure_registry.csv'); new=pd.read_csv(P/'R6H2_Candidate_Graphs.csv')
assert not set(reg.chemical)&set(new.chemical)
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=False)
D={};keys={}
for r in pd.concat([reg[['chemical','SMILES']],new[['chemical','SMILES']]]).itertuples():
 m=Chem.MolFromSmiles(r.SMILES); assert m is not None and len(Chem.GetMolFrags(m))==1,r.chemical
 D[r.chemical]=gen.GetFingerprint(m);keys[r.chemical]=Chem.MolToInchiKey(m).split('-')[0]
# Pair similarity exactly as original pipeline: mean of parent and product Tanimoto.
candidates=[('ALD-1','Aldicarb','Aldicarb sulfoxide'),('ALD-2','Aldicarb','Aldicarb sulfone')]
rows=[];summary=[]
for run,count in [('baseline',21),('primary_abstract',22),('secondary_sensitivity',24)]:
 d=pd.read_csv(P/f'{run}_EC50_pairs.csv'); assert len(d)==count and d.Candidate_ID.is_unique
 for cid,a,b in candidates:
  sub=[]
  for r in d.itertuples():
   if {keys[a],keys[b]}&{r.parent_key.split('-')[0],r.product_key.split('-')[0]}: continue
   ps=DataStructs.TanimotoSimilarity(D[a],D[r.Parent]);ts=DataStructs.TanimotoSimilarity(D[b],D[r.Product_or_Material]);s=(ps+ts)/2
   sub.append(dict(run=run,candidate_id=cid,reference_id=r.Candidate_ID,parent_similarity=ps,product_similarity=ts,pair_similarity=s,at_least_0_5=s>=.5,interpretation='STRUCTURE_ONLY_NOT_AD_OR_PREDICTION'))
  rows.extend(sub); best=max(sub,key=lambda x:x['pair_similarity'])
  summary.append(dict(run=run,candidate_id=cid,reference_pairs_compared=len(sub),nearest_reference=best['reference_id'],max_pair_similarity=best['pair_similarity'],count_ge_0_5=sum(x['at_least_0_5'] for x in sub)))
pd.DataFrame(rows).to_csv(P/'R6H2_Structure_Only_Similarities.csv',index=False);pd.DataFrame(summary).to_csv(P/'R6H2_Neighbour_Summary.csv',index=False)
e=pd.read_csv(P/'R6H2_Evidence_Register.csv'); assert e.added_to_model.eq('NO').all() and e.scientific_release.eq('NO').all()
status=dict(stage='R6H2',mode='EXPLORATORY_NOT_VALIDATED',screened_numeric_or_bound_comparisons=len(e),dispositions=e.disposition.value_counts().to_dict(),new_point_model_labels=0,prior_cohort_sizes=[21,22,24],new_model_fits=0,structure_only_comparisons=len(rows),max_candidate_pair_similarity=max(x['pair_similarity'] for x in rows),candidate_comparisons_ge_0_5=sum(x['at_least_0_5'] for x in rows),rdkit=rdBase.rdkitVersion,decision='STOP_FOCUSED_ROUND_NO_NEW_ELIGIBLE_MATCHED_POINT_PAIRS')
(P/'R6H2_STATUS.json').write_text(json.dumps(status,indent=2)+'\n');print(json.dumps(status,indent=2));print(pd.DataFrame(summary).to_string(index=False))
