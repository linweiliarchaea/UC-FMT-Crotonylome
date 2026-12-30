import pandas as pd,numpy as np
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
r,a=[pd.read_csv('limma_'+n+'.csv',low_memory=False) for n in ['RNR','interaction']]
d=a[a.Contrast.str.startswith('DID')].copy()
for x in (r,d):
 x['week']=x.Contrast.str.extract('W([0-9]+)').astype(int)
 x['hit']=(x['P.Value']<.05)&(x.log2FC.abs()>=np.log2(1.5))
 assert not x.duplicated(['Feature','week']).any()
b=r[r.week==0].set_index('Feature')
v=r.pivot(index='Feature',columns='week',values='log2FC')
base=b[b.hit].copy()
base['consistent']=v.mul(v[0],axis=0).gt(0).all(axis=1)
z=d.merge(b[['P.Value','log2FC']].rename(columns={'P.Value':'baseline_P','log2FC':'baseline_FC'}),on='Feature',how='left').merge(r[['Feature','week','hit']].rename(columns={'hit':'post_hit'}),on=['Feature','week'],how='left')
z['emergent']=z.hit&(z.baseline_P>=.05)&z.post_hit.eq(True)
z['DID']=z.log2FC
base.to_csv('baseline.csv')
z[z.hit].to_csv('interactions.csv',index=False)
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
ink='#172f43';red='#bd3744';blue='#2065a1'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.size':10,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9aabb6'})
def ranktab(x):
 x=x.assign(effect=x.log2FC.abs()).sort_values(['effect','P.Value','Feature','week'],ascending=[False,True,True,True]).drop_duplicates('Feature').copy()
 x['rank_in_dataset']=x.groupby('dataset').cumcount()+1
 return x
bl=ranktab(base[base.consistent].reset_index())
pairs=[f'pairs_{g}_W{t}_vs_W0' for g in ['R','NR'] for t in [1,8,12]]
z['coverage']=(z[pairs].min(axis=1,skipna=False)>=3)&(z.groupby('Feature').week.transform('size')==3)
z=z.merge(r[['dataset','Feature','week','log2FC','P.Value','FDR']].rename(columns={'log2FC':'RNR_log2FC','P.Value':'RNR_P','FDR':'RNR_FDR'}),on=['dataset','Feature','week'],how='left',validate='1:1')
joint=z[z.hit & z.post_hit.eq(True)].copy()
joint.to_csv('joint_visits.csv',index=False)
dy=ranktab(joint).sort_values(['coverage','effect','P.Value','Feature'],ascending=[False,False,True,True])
assert (len(joint),len(dy),dy.coverage.sum())==(120,117,52)
dy['DID_direction']=np.where(dy.DID>0,'Positive','Negative')
dy['direction_rank']=dy.groupby(['dataset','DID_direction']).cumcount()+1
dy['selected']=dy.direction_rank.eq(1)
dy['extra_FDR']=dy.Feature.isin(joint.loc[joint.FDR<.05,'Feature'])&~dy.selected
dy.to_csv('longitudinal_ranked.csv',index=False)
bl['W0_direction']=np.where(bl.log2FC>0,'Higher in R','Lower in R')
bl['direction_rank']=bl.groupby(['dataset','W0_direction']).cumcount()+1
bl['selected']=bl.direction_rank.eq(1)
bl.to_csv('baseline_ranked.csv',index=False)
w=dy[dy.selected].copy()
w['order']=w.dataset.map({'microbiome_protein':0,'host_protein':1,'microbiome_Kcr':2,'host_Kcr':2})
w=w.sort_values(['DID_direction','order'],ascending=[False,True])
pick=pd.concat([bl[bl.selected],dy[dy.extra_FDR],w],ignore_index=True)
pick['basis']=['Baseline']*5+['FDR exception']+['Joint']*6
pick['panel']=list('CDEFGHIJKLMN')
pick.to_csv('selection.csv',index=False)
ids=pick.Feature.tolist()
pick.loc[5:,['panel','basis','dataset','Feature','week','RNR_log2FC','RNR_P','RNR_FDR','DID','P.Value','FDR','coverage']+pairs].rename(columns={'P.Value':'DID_P','FDR':'DID_FDR'}).to_csv('longitudinal_selected.csv',index=False)
assert len(set(ids)) == 12
for x,n in [(r,'RNR'),(z,'DID')]:
    x[x.Feature.isin(ids)].to_csv('shown_'+n+'.csv',index=False)
