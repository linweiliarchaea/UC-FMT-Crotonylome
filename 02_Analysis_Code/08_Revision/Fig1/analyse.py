from pathlib import Path
import numpy as np,pandas as pd, scipy.stats as st,sys
root=Path(sys.argv[1] if len(sys.argv)>1 else 'inputs')
m=pd.read_csv('samples.csv')
assert not m.duplicated(['Patient_ID','week']).any() and m.Sample_ID.nunique()==87
assert m.groupby('Patient_ID').Response.nunique().max()==1
groups=['Responder','Non-responder']
vis=[]; pooled=[]; paired=[];tests=[];summary=[]
def test(fam,target,metric,method,a,b):
 a=np.asarray(a);b=np.asarray(b)
 if method=='signed':
  assert np.all(a!=b) and len(set(abs(a-b)))==len(a)
  q=st.wilcoxon(a,b,method='exact')
 else:q=st.mannwhitneyu(a,b,method='exact' if len(np.unique(np.r_[a,b]))==len(a)+len(b) else 'asymptotic')
 tests.append([fam,target,metric,method,len(a),len(b),np.median(a),np.median(b),np.median(a-b) if method=='signed' else np.median(a)-np.median(b),q.statistic,q.pvalue])
for f in ['protein','Kcr']:
 a=pd.read_csv(root/(f+'.tsv'),sep='\t')
 assert not a.duplicated(['Protein.accession']+(['Position'] if f=='Kcr' else [])).any()
 a=a[m.Sample_ID].gt(0)
 m[f]=a.sum().values
 for w in [0,1,8,12]:
  y=[]
  for g in groups:
   u=m.loc[(m.week==w)&(m.Response==g),f];y.append(u)
   lo,hi=st.t.interval(.95,len(u)-1,loc=u.mean(),scale=u.sem())
   vis.append([f,w,g,len(u),u.mean(),u.std(),lo,hi,u.median(),*u.quantile([.25,.75])])
  test('Visit',f,'W'+str(w),'MW',*y)
 for g in groups:
  t=m[m.Response==g].pivot(index='Patient_ID',columns='week',values='Sample_ID')[[0,12]]
  both=t.dropna()
  for name,h in [('All available',t),('Matched only',both)]:
   x,y=[a[h[i].dropna()].any(axis=1) for i in (0,12)]
   pooled.append([f,g,name,h[0].count(),h[12].count(),(x&~y).sum(),(x&y).sum(),(~x&y).sum(),x.sum(),y.sum(),100*(x&y).sum()/x.sum()])
  for pid,(u,v) in both.iterrows():
   x,y=a[u],a[v]
   paired.append([pid,g,f,u,v,x.sum(),y.sum(),y.sum()-x.sum(),(x&y).sum(),100*(x&y).sum()/x.sum(),100*(x&y).sum()/(x|y).sum()])
p=pd.DataFrame(paired,columns='Patient Response Feature Sample0 Sample12 W0 W12 Change Shared Retention Jaccard'.split())
p.to_csv('paired.csv',index=False)
for f,d in p.groupby('Feature'):
 for g in groups:
  t=d[d.Response==g];test('Within_count',f,g,'signed',t.W12,t.W0)
 test('Change_between',f,'R minus NR','MW',*[d[d.Response==g].Change for g in groups])
for metric in ['Retention','Jaccard']:
 for g in groups:
  t=p[p.Response==g].pivot(index='Patient',columns='Feature',values=metric)
  test('Within_overlap',g,metric,'signed',t.protein,t.Kcr)
 for f in ['protein','Kcr']:test('Between_overlap',f,metric,'MW',*[p.loc[(p.Response==g)&(p.Feature==f),metric] for g in groups])
m.to_csv('samples.csv',index=False)
q=pd.DataFrame(tests,columns='Family Target Comparison Test N1 N2 Median1 Median2 Median_difference Statistic P'.split())
q['BH']=q.groupby('Family').P.transform(st.false_discovery_control)
q.to_csv('tests.csv',index=False);print(q.round(5).to_string(index=False))
pd.DataFrame(vis,columns='Feature Week Response N Mean SD Low High Median Q1 Q3'.split()).to_csv('visits.csv',index=False)
pd.DataFrame(pooled,columns='Feature Response Pool N0 N12 Only0 Shared Only12 Total0 Total12 Retention'.split()).to_csv('pooled.csv',index=False)
