from pathlib import Path
import pandas as pd, numpy as np, json, hashlib
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors, rdMolDescriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import LeaveOneGroupOut
import sklearn
P=Path(__file__).resolve().parent
MODE='EXPLORATORY_NOT_VALIDATED'
# Explicit name-to-graph map; identity of the tested material remains unconfirmed.
extras=[
('DM-diazepam (nordiazepam)','C1C(=O)NC2=C(C=C(C=C2)Cl)C(=N1)C3=CC=CC=C3','https://pubchem.ncbi.nlm.nih.gov/compound/2997','PUBCHEM_ALIAS'),
('DM-methylparaben (4-hydroxybenzoic acid)','O=C(O)c1ccc(O)cc1','https://pubchem.ncbi.nlm.nih.gov/compound/135','NAME_DERIVED_GRAPH'),
('DM-naproxen (O-desmethylnaproxen)','C[C@@H](C1=CC2=C(C=C1)C=C(C=C2)O)C(=O)O','https://pubchem.ncbi.nlm.nih.gov/compound/13393711','PUBCHEM_ALIAS'),
('Fenoxaprop-p-ethyl (FE)','CCOC(=O)[C@@H](C)OC1=CC=C(C=C1)OC2=NC3=C(O2)C=C(C=C3)Cl','https://pubchem.ncbi.nlm.nih.gov/compound/91707','PUBCHEM_ALIAS'),
('Fenoxaprop-P acid (FA)','C[C@H](C(=O)O)OC1=CC=C(C=C1)OC2=NC3=C(O2)C=C(C=C3)Cl','https://pubchem.ncbi.nlm.nih.gov/compound/11949285','PUBCHEM_ALIAS'),
('6-chloro-2,3-dihydrobenzoxazol-2-one (CDHB)','C1=CC2=C(C=C1Cl)OC(=O)N2','https://pubchem.ncbi.nlm.nih.gov/compound/29858','PUBCHEM_ALIAS'),
('Ethyl 2-(4-hydroxyphenoxy)propanoate (EHPP)','CCOC(=O)C(C)Oc1ccc(O)cc1','https://pubchem.ncbi.nlm.nih.gov/compound/3017597','NAME_DERIVED_GRAPH_STEREO_UNSPECIFIED'),
('CBOP (4-[(6-chloro-2-benzoxazolyl)oxy]phenol)','C1=CC(=CC=C1O)OC2=NC3=C(O2)C=C(C=C3)Cl','https://pubchem.ncbi.nlm.nih.gov/compound/155475','PUBCHEM_ALIAS'),
('Nitroso imidacloprid','C1CN(C(=N1)NN=O)CC2=CN=C(C=C2)Cl','https://pubchem.ncbi.nlm.nih.gov/compound/183033','PUBCHEM_ALIAS_TAUTOMER_PROVISIONAL'),
('IN-QFD61','CC(=O)c1csc(n1)C1CCN(C(=O)Cn2nc(C(F)(F)F)cc2C)CC1','https://efsa.onlinelibrary.wiley.com/doi/10.2903/j.efsa.2016.4504','REGULATORY_NAME_DERIVED_GRAPH'),
('IN-QPS10','Fc1cccc(F)c1C2CC(=NO2)c3csc(n3)C4CCNCC4','https://efsa.onlinelibrary.wiley.com/doi/10.2903/j.efsa.2019.5759','REGULATORY_PUBLISHED_SMILES'),
('IN-S2K66','OC(CCc1c(F)cccc1F)c2csc(n2)C3CCN(C(=O)Cn4nc(C(F)(F)F)cc4C)CC3','https://www.epa.gov/pesticide-science-and-assessing-pesticide-risks/aquatic-life-benchmarks-and-ecological-risk','REGULATORY_NAME_DERIVED_GRAPH'),
('IN-S2K67','CC(O)c1csc(n1)C1CCN(C(=O)Cn2nc(C(F)(F)F)cc2C)CC1','https://www.epa.gov/pesticide-science-and-assessing-pesticide-risks/aquatic-life-benchmarks-and-ecological-risk','REGULATORY_NAME_DERIVED_GRAPH')]
reg=pd.read_csv(P/'R6D_PubChem_Candidates.csv'); ref=pd.read_csv(P/'R6D_Reference_Descriptors.csv'); data=pd.read_csv(P/'R6C_Point_Test_Subset.csv')
D={}; records=[]; fpgen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
features=['MW','logP','TPSA','HBD','HBA','RotB','RingCount','FractionCSP3','FormalCharge']
def add(name,smi,url,origin,key=None,formula=None,mw=None):
 m=Chem.MolFromSmiles(smi); assert m is not None and len(Chem.GetMolFrags(m))==1,name
 ik=Chem.MolToInchiKey(m); f=rdMolDescriptors.CalcMolFormula(m); w=Descriptors.MolWt(m)
 if key is not None: assert key==ik,name
 if formula is not None: assert f==formula,name
 if mw is not None: assert abs(w-mw)<0.15,name
 vals=[w,Descriptors.MolLogP(m),Descriptors.TPSA(m),Descriptors.NumHDonors(m),Descriptors.NumHAcceptors(m),Descriptors.NumRotatableBonds(m),rdMolDescriptors.CalcNumRings(m),rdMolDescriptors.CalcFractionCSP3(m),Chem.GetFormalCharge(m)]
 sc=MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False)
 D[name]=(m,fpgen.GetFingerprint(m),np.array(vals),ik,sc,origin)
 records.append(dict(chemical=name,SMILES=Chem.MolToSmiles(m),InChIKey=ik,formula=f,source=url,origin=origin,reference_key_check='MATCH' if key else 'NOT_AVAILABLE',tested_material_confirmed='NO',scaffold=sc,**dict(zip(features,vals))))
for r in ref.itertuples(): add(r.chemical,r.canonical_smiles,r.reference_url,'ARCHIVED_REFERENCE',r.inchikey,r.formula,r.MW)
for r in reg[reg.status.eq('UNIQUE_REGISTRY_CANDIDATE')].itertuples(): add(r.chemical,r.smiles,r.query_url,'UPLOADED_PUBCHEM_CANDIDATE',r.inchikey,r.formula,r.mw)
extras.extend([('Parathion', 'CCOP(=S)(OCC)Oc1ccc([N+](=O)[O-])cc1', 'https://pubchem.ncbi.nlm.nih.gov/compound/991', 'PUBCHEM_REFERENCE'), ('Paraoxon', 'CCOP(=O)(OCC)Oc1ccc([N+](=O)[O-])cc1', 'https://pubchem.ncbi.nlm.nih.gov/compound/9395', 'PUBCHEM_REFERENCE'), ('Diuron', 'CN(C)C(=O)Nc1ccc(Cl)c(Cl)c1', 'https://pubmed.ncbi.nlm.nih.gov/20044149/', 'NAME_DERIVED_GRAPH'), ('3,4-Dichlorophenylurea', 'NC(=O)Nc1ccc(Cl)c(Cl)c1', 'https://pubmed.ncbi.nlm.nih.gov/20044149/', 'NAME_DERIVED_GRAPH'), ('3,4-Dichloroaniline', 'Nc1ccc(Cl)c(Cl)c1', 'https://pubmed.ncbi.nlm.nih.gov/20044149/', 'NAME_DERIVED_GRAPH')])
for e in extras: add(*e)
pd.DataFrame(records).to_csv(P/'R6F_Structure_Registry.csv',index=False)
for i,r in data.iterrows():
 p,q=D.get(r.Parent),D.get(r.Product_or_Material)
 if p is None or q is None: continue
 data.loc[i,'structure_complete']=True
 for side,s in [('parent',p),('product',q)]:
  data.loc[i,side+'_key']=s[3]; data.loc[i,side+'_graph_source']=s[5]; data.loc[i,side+'_graph_MW']=s[2][0]
 data.loc[i,'molar_delta_pX50']=r.Reported_LogPotency_Point+(np.log10(q[2][0]/p[2][0]) if r.Reported_Ratio_Basis=='MASS' else 0)
 data.loc[i,'within_pair_tanimoto']=DataStructs.TanimotoSimilarity(p[1],q[1])
 data.loc[i,'mode']=MODE
 data.loc[i,'scientific_release']='NO'
data['structure_complete']=data['structure_complete'].eq(True)
data['mode']=MODE;data['scientific_release']='NO'
data.to_csv(P/'R6F_Pair_Staging.csv',index=False)
complete=data[data.structure_complete].copy()
# Connected components for shared study or any shared chemical connectivity; optionally shared nonempty Murcko scaffold.
def group_labels(g,scaffold=False):
 roots=list(range(len(g))); seen={}
 def find(i):
  while roots[i]!=i: roots[i]=roots[roots[i]];i=roots[i]
  return i
 for i,r in enumerate(g.itertuples()):
  toks=['study:'+r.Leakage_Group]
  for name in [r.Parent,r.Product_or_Material]:
   s=D[name];toks.append('key:'+s[3].split('-')[0]);
   if scaffold and s[4]: toks.append('scaffold:'+s[4])
  for t in toks:
   if t in seen: roots[find(i)]=find(seen[t])
   else: seen[t]=i
 return np.array(['G'+str(find(i)) for i in range(len(g))])
metrics=[];pred=[];splits=[]
def run(g,scenario,target,scaffold):
 g=g.reset_index(drop=True); groups=group_labels(g,scaffold); n=len(g); ng=len(set(groups)); base=dict(scenario=scenario,target=target,n_pairs=n,n_groups=ng,grouping='study+connectivity+scaffold' if scaffold else 'study+connectivity',mode=MODE)
 if ng<3 or n<6: metrics.append(dict(**base,model='NONE',status='SKIP_INSUFFICIENT_GROUPS_OR_ROWS'));return
 y=g[target].to_numpy(); X=[];S=np.zeros((n,n));
 for i,r in enumerate(g.itertuples()):
  p,q=D[r.Parent],D[r.Product_or_Material]; X.append(np.r_[p[2],q[2],q[2]-p[2],r.within_pair_tanimoto])
  for j,s in enumerate(g.itertuples()):
   a,b=D[s.Parent],D[s.Product_or_Material];S[i,j]=(DataStructs.TanimotoSimilarity(p[1],a[1])+DataStructs.TanimotoSimilarity(q[1],b[1]))/2
 X=np.array(X)
 def ra(i,idx):
  # one best neighbor per independent group, top 3 groups; deterministic ties
  best=[]
  for h in sorted(set(groups[idx])):
   k=max([j for j in idx if groups[j]==h],key=lambda j:(S[i,j],-j));best.append(k)
  best=sorted(best,key=lambda j:(-S[i,j],j))[:3];w=np.maximum(S[i,best],1e-8); v=float(np.average(y[best],weights=w));return np.array([v,float(w.max()),float(w.mean()),float(np.std(y[best]))]),best
 for tr,te in LeaveOneGroupOut().split(X,y,groups):
  assert not set(groups[tr])&set(groups[te]); w=np.array([1/sum(groups[tr]==groups[i]) for i in tr]);w=w/w.mean()
  med=float(np.median([np.median(y[tr][groups[tr]==h]) for h in set(groups[tr])]))
  rf=RandomForestRegressor(n_estimators=300,max_depth=3,min_samples_leaf=2,max_features=0.7,random_state=42,n_jobs=1).fit(X[tr],y[tr],sample_weight=w)
  r_train=np.array([ra(i,tr[groups[tr]!=groups[i]])[0] for i in tr]); r_test=np.array([ra(i,tr)[0] for i in te]);
  ridge=make_pipeline(StandardScaler(),Ridge(alpha=10.0));ridge.fit(np.c_[X[tr],r_train],y[tr],ridge__sample_weight=w)
  ps={'group_median':np.full(len(te),med),'RF_descriptors':rf.predict(X[te]),'read_across':r_test[:,0],'qRASAR_ridge_crossfit':ridge.predict(np.c_[X[te],r_test])}
  for a,i in enumerate(te):
   v,best=ra(i,tr);splits.append(dict(scenario=scenario,target=target,grouping=base['grouping'],group=groups[i],test_id=g.Candidate_ID[i],train_ids=';'.join(g.Candidate_ID.iloc[tr]),neighbor_ids=';'.join(g.Candidate_ID.iloc[best]),max_pair_similarity=v[1]))
   for model,values in ps.items(): pred.append(dict(**base,model=model,candidate_id=g.Candidate_ID[i],held_out_group=groups[i],observed=y[i],predicted=values[a],max_pair_similarity=v[1],diagnostic_similarity_ge_0_5=bool(v[1]>=.5)))
 for model in ps:
  f=pd.DataFrame([r for r in pred if r['scenario']==scenario and r['target']==target and r['grouping']==base['grouping'] and r['model']==model]);err=f.predicted-f.observed
  metrics.append(dict(**base,model=model,status='TESTED_NOT_VALIDATED',MAE=abs(err).mean(),RMSE=np.sqrt((err**2).mean()),group_macro_MAE=f.assign(a=abs(err)).groupby('held_out_group').a.mean().mean(),mean_max_similarity=f.max_pair_similarity.mean(),fraction_similarity_ge_0_5=f.diagnostic_similarity_ge_0_5.mean()))
for ep,g in complete.groupby('Endpoint_Stratum'):
 for sc in [False,True]: run(g,ep+'_all_molar','molar_delta_pX50',sc)
 if ep=='EC50_REPORTED':
  run(g[g.Reported_Ratio_Basis=='MASS'],'EC50_mass_only','Reported_LogPotency_Point',False)
  # No regulatory separate-assay or inferred tautomer sensitivity; retain only well-defined graph sources.
  s=g[~g.Pairing_Design.eq('REGULATORY_SEPARATE_TESTS') & ~g.Candidate_ID.eq('P7H-CHENG-IMI-NITROSO')]
  run(s,'EC50_no_regulatory_or_nitroso','molar_delta_pX50',False)
pd.DataFrame(metrics).to_csv(P/'R6F_Model_Metrics.csv',index=False);pd.DataFrame(pred).to_csv(P/'R6F_OOF_Predictions.csv',index=False);pd.DataFrame(splits).to_csv(P/'R6F_Split_Audit.csv',index=False)
status=dict(mode=MODE,approved_labels=0,point_test_pairs=len(data),structure_registry_names=len(D),structure_complete_pairs=len(complete),missing_pairs=data.loc[~data.structure_complete,'Candidate_ID'].tolist(),endpoint_counts=complete.Endpoint_Stratum.value_counts().to_dict(),rdkit=rdBase.rdkitVersion,sklearn=sklearn.__version__)
(P/'R6F_STATUS.json').write_text(json.dumps(status,indent=2));print(json.dumps(status,indent=2));print(pd.DataFrame(metrics).to_string(index=False))
