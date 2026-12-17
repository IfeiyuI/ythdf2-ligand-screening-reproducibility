from pathlib import Path
import pandas as pd,numpy as np
out=Path(__file__).parent
labels={'MLP5_pred':'MLP ensemble','RIDGE_pred':'Ridge','MEAN_pred':'Mean','Median':'Median','Extra trees':'Extra trees','Random forest':'Random forest','Gradient boosting':'Boosting'}
def weights(series,k):
 threshold=series.nsmallest(k).max();lower=series<threshold;equal=series==threshold
 return lower.astype(float)+equal.astype(float)*(k-lower.sum())/equal.sum()
rows=[]
for f in sorted(out.glob('2026*.tsv.gz')):
 t=pd.read_table(f);assert len(t)==18029
 for col,label in labels.items():
  diff=t[col]-t.y_true
  rho=np.nan
  if t[col].nunique()>1:
   a=t[col].rank().to_numpy();b=t.y_true.rank().to_numpy();a-=a.mean();b-=b.mean();rho=(a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum())
  recall=100*(weights(t.y_true,181)*weights(t[col],1803)).sum()/181
  rows.append([t.split_seed.iloc[0],t.scheme.iloc[0],label,abs(diff).mean(),np.sqrt(np.mean(diff**2)),rho,recall])
m=pd.DataFrame(rows,columns=['seed','scheme','model','MAE','RMSE','rho','recall']);m.to_csv(out/'metrics.tsv',sep='\t',index=False);print(m.groupby(['scheme','model']).mean(numeric_only=True).round(4).to_string())

