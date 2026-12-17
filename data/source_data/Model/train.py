from pathlib import Path
import sys,hashlib,time,os
os.environ['OMP_NUM_THREADS']='6'
os.environ['OPENBLAS_NUM_THREADS']='2'
import numpy as np,pandas as pd
from sklearn.ensemble import ExtraTreesRegressor,RandomForestRegressor,HistGradientBoostingRegressor
from scipy.stats import spearmanr
sys.path.insert(0,str(next(p for p in Path('99_tmp').glob('r15_rdkit*') if (p/'rdkit/Chem').is_dir()).resolve()))
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as fg
p=Path('<local-source-path>');out=Path(__file__).parent
pool=pd.read_table(p/'recovered/hpc/pool.tsv.gz',usecols=['state_id','prepared_smiles','qvina_score']).set_index('state_id',verify_integrity=True)
manifest=pd.read_table(p/'ml_new/SPLIT_MANIFEST.tsv.gz',usecols=['record_id','fp_sha256','split_seed','scheme','role','murcko_key'],keep_default_na=False)
pred=pd.read_table(p/'ml_new/TEST_PREDICTIONS.tsv.gz');gen=fg.GetMorganGenerator(radius=2,fpSize=1024)
x=np.zeros((len(pool),1024),dtype='uint8');keys=manifest.query('scheme=="R" and split_seed==20261102').set_index('record_id').loc[pool.index].fp_sha256.to_numpy()
for i,t in enumerate(pool.prepared_smiles):
 x[i]=gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(t));assert hashlib.sha256(np.packbits(x[i],bitorder='little')).hexdigest()[:16]==keys[i],i
print('verified',len(x),flush=True);rows=[]
for (seed,scheme),sub in manifest[manifest.scheme.isin(['R','S'])].groupby(['split_seed','scheme']):
 if (out/f'{seed}_{scheme}.tsv.gz').exists():continue
 z=sub.set_index('record_id').loc[pool.index];fit=z.role=='FIT';test=z.role=='TEST';assert test.sum()==18029
 if scheme=='S':assert not (set(z[fit].murcko_key)&set(z[test].murcko_key)) - {""}
 y=pool.qvina_score[fit].to_numpy();t=pred[(pred.scheme==scheme)&(pred.split_seed==seed)].set_index('record_id').loc[pool.index[test]].copy();assert np.allclose(t.y_true,pool.qvina_score[test]);assert np.isclose(y.mean(),t.MEAN_pred.iloc[0]);t['Median']=np.median(y)
 for name,model in [('Extra trees',ExtraTreesRegressor(n_estimators=100,max_features=.1,min_samples_leaf=2,n_jobs=6,random_state=seed)),('Random forest',RandomForestRegressor(n_estimators=100,max_features=.1,min_samples_leaf=2,n_jobs=6,random_state=seed)),('Gradient boosting',HistGradientBoostingRegressor(max_iter=150,early_stopping=False,random_state=seed))]:
  start=time.time();model.fit(x[fit],y);t[name]=model.predict(x[test]);print(seed,scheme,name,round(time.time()-start,1),flush=True)
 t.to_csv(out/f'{seed}_{scheme}.tsv.gz',sep='\t');

