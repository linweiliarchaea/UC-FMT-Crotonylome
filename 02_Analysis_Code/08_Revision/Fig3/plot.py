import os, pandas as pd,numpy as np
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
ink='#172f43';red='#bd3744';blue='#2065a1'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.size':10,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9aabb6'})
r=pd.read_csv('shown_RNR.csv')
z=pd.read_csv('shown_DID.csv')
pick=pd.read_csv('selection.csv')
pick['panel']=list('CDEFGHIJKLMN')
pick.to_csv('selection.csv',index=False)
ids=pick.Feature.tolist()
annot=pd.read_csv('function.csv').set_index('Feature').loc[ids]
annot['Panel']=pick.panel.tolist()
annot.to_csv('annotations.csv',encoding='utf-8-sig')
names=annot.display.tolist()
labs=names
fig=plt.figure(figsize=(13.4,16))
mpl.rcParams['svg.fonttype']='none'
cm=LinearSegmentedColormap.from_list('div',['#215b91','#a4cce4','#f8f9fa','#f3b6a7','#ac293d'])
classes={'host_protein':'Host protein','microbiome_protein':'Microbial protein','host_Kcr':'Host Kcr','microbiome_Kcr':'Microbial Kcr'}
tags=pick.dataset.map(classes).tolist()
assert all(tags)
for src in [r,z]:
 assert all(src[src.Feature==f].dataset.unique().tolist()==[ds] for f,ds in zip(ids,pick.dataset))
def color(k):return '#096c61' if tags[k].startswith('Microbial') else '#704397'
fig.text(.043,.910,'Origin & type',weight='bold',size=10)
fig.text(.339,.910,'Protein annotation / Feature ID',weight='bold',ha='right',size=10)
for k,tag in enumerate(tags):
 yy=.892-.285*(k+.5)/len(ids)
 fig.text(.339,yy+.005,names[k],ha='right',va='center',weight='bold',color=ink,size=9.1)
 fig.text(.339,yy-.005,ids[k],ha='right',va='center',size=9.1,color=ink)
 fig.text(.043,yy+.005,pick.panel.iloc[k]+"   "+tag,color=color(k),size=9.4,va='center',weight='bold')
 genus=annot.genus.iloc[k]
 label=genus if pd.notna(genus) and genus!='unknown' else ('Genus unresolved' if tag.startswith('Microbial') else 'H. sapiens')
 fig.text(.061,yy-.005,label,color='#4b5f6b',size=8.8,va='center',style='italic' if label!='Genus unresolved' else 'normal')
pd.DataFrame(dict(Feature=ids,Label=labs,Class=tags,Panel=pick.panel,Gene=pick['Gene name'],Description=pick['Protein description'])).to_csv('feature_labels.csv',index=False,encoding='utf-8-sig')
for i,(x,left,w,ttl,sub) in enumerate([(r,.348,.341,'A   Between-group differences','R − NR at each visit  ·  log₂ fold change'),(z,.721,.256,'B   Group × time interactions','Change in R − change in NR  ·  DID')]):
 fig.text(left,.958,ttl,weight='bold',size=12)
 fig.text(left,.935,sub,size=9)
 ax=fig.add_axes([left,.607,w,.285])
 weeks=[0,1,8,12][i:]
 mat=x.pivot(index='Feature',columns='week',values='log2FC').reindex(index=ids,columns=weeks)
 im=ax.imshow(mat,aspect='auto',vmin=-4,vmax=4,cmap=cm)
 ax.set_xticks(range(len(weeks)),['W'+str(t) for t in weeks]);ax.xaxis.tick_top()
 ax.set_yticks(range(len(ids)),['']*len(ids))
 ax.tick_params(length=0,pad=6,labelsize=9.5)
 for sp in ax.spines.values():sp.set_visible(False)
 for j in range(len(ids)+1):ax.axhline(j-.5,color='white',lw=4 if j in (5,6) else 1)
 for j in range(len(weeks)+1):ax.axvline(j-.5,color='white',lw=3 if j==1 and not i else 1)
 for row,f in enumerate(ids):
  for col,t in enumerate(weeks):
   q=x[(x.Feature==f)&(x.week==t)]
   if q.empty:ax.text(col,row,'—',ha='center',va='center');continue
   u=q.iloc[0];val=u.log2FC
   ax.text(col-.035,row,f'{val:+.2f}',va='center',ha='center',color='white' if abs(val)>2.7 else ink,size=9.5,weight='bold' if u.hit else 'normal')
   if u.hit:
    star=u.FDR<.05
    ax.plot(col+.34,row,marker='*' if star else 'D',ms=11 if star else 4.7,color='#ffcd47' if star else ('white' if abs(val)>2.7 else ink))
   if i and u.emergent:ax.text(col-.39,row,'E',size=8,weight='bold',ha='center',va='center',color='white' if abs(val)>2.7 else ink)
fig.text(.017,.832,"Baseline-associated",rotation=90,ha="center",va="center",weight="bold",size=9)
fig.text(.017,.689,"Differential longitudinal changes",rotation=90,ha="center",va="center",weight="bold",size=9)
fig.text(.5,.555,"★  Rubrerythrin family (MH0422_GL0130076) at W12   ·   DID FDR = 0.0276   ·   R vs NR FDR = 0.756   ·   Paired R/NR = 1/2",ha="center",fontsize=9)
cb=fig.colorbar(im,cax=fig.add_axes([.033,.580,.21,.011]),orientation='horizontal',ticks=[-4,-2,0,2,4],extend='both')
cb.ax.tick_params(length=2,labelsize=8)
fig.text(.284,.579,'◆  P < 0.05 and |effect| ≥ log₂(1.5)',size=9.5)
fig.text(.57,.579,'★',color='#bb7900',size=15)
fig.text(.595,.579,'Also BH FDR < 0.05',size=9.5)
fig.text(.75,.579,'E   Treatment-emergent    —   No estimate',size=9.5)
from matplotlib.ticker import MaxNLocator
sty=[('R',red,'o'),('NR',blue,'s')]
fig.legend([Line2D([],[],color=c,marker=m) for g,c,m in sty],['Responders','Non-responders'],loc='center right',bbox_to_anchor=(.99,.529),frameon=False,ncol=2)
fig.text(.025,.529,'C–G   Baseline-associated',weight='bold',size=12,va='center')
fig.text(.32,.529,'H–N   Differential longitudinal changes',weight='bold',size=12,va='center')
out=[]
weeks=[0,1,8,12]
for k,f in enumerate(ids):
 base=k<5
 v=r[r.Feature==f].set_index('week')
 d=z[z.Feature==f].set_index('week')
 q=v if base else d
 ref=v.loc[0,'log2FC']
 row,col=divmod(k,4)
 l=.051+col*.241
 y=.381-row*.158
 ax=fig.add_axes([l,y,.198,.088])
 name=names[k]+(' · '+annot.Site.iloc[k] if pd.notna(annot.Site.iloc[k]) else '')
 fig.text(l-.019,y+.113,pick.panel.iloc[k]+'   '+name,size=9.8 if len(name)<28 else 9.1,weight='bold')
 fig.text(l-.019,y+.097,tags[k]+'   /   '+('vs NR at W0' if base else 'change from W0'),size=9,color=color(k),weight='bold')
 ax.set_axisbelow(True)
 ax.grid(axis='y',color='#dde5eb',lw=.65)
 ax.axhline(0,color='#8999a5',lw=.85,ls='--')
 ax.set_xlim(-.32,3.33)
 ax.set_xticks(range(4),['W'+str(t) for t in weeks])
 ax.tick_params(labelsize=9,length=2)
 ax.yaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
 if col==0:ax.set_ylabel('log₂ relative level' if row==0 else 'log₂ effect',size=9)
 for g,c,m in sty:
  offset=ref if base and g=='R' else 0.
  values=[offset]
  for i,t in enumerate(weeks):
   val=offset if not t else d.loc[t,g+'_change']+offset if t in d.index else np.nan
   lo,hi=(d.loc[t,g+'_low'],d.loc[t,g+'_high']) if not base and t in d.index else (np.nan,np.nan)
   if t:values.append(val)
   count=v.iloc[0][f'n_{g}_W{t}'] if base else v.iloc[0][f'pairs_{g}_W{t}_vs_W0'] if t else np.nan
   out.append([pick.panel.iloc[k],f,g,t,'NR W0' if base else 'own W0',val,lo,hi,count])
   if np.isfinite(lo):ax.vlines(i,lo,hi,color=c,lw=1.2);ax.hlines([lo,hi],i-.06,i+.06,color=c,lw=1.2)
  ax.plot(range(4),values,marker=m,color=c,ms=5,lw=1.65)
  if g=='R':rv=np.array(values)
  else:assert np.allclose(rv-values,q.log2FC.reindex(weeks).to_numpy() if base else [0]+q.log2FC.reindex(weeks[1:]).tolist(),equal_nan=True)
 ax.margins(y=.18)
 ax.text(-.30,-.257,'n' if base else 'Pairs',transform=ax.get_xaxis_transform(),ha='right',size=8,color='#46596d')
 for i,t in enumerate(weeks):
  lab='/'.join(str(int(v.iloc[0][f'n_{g}_W{t}' if base else f'pairs_{g}_W{t}_vs_W0'])) for g in ['R','NR']) if base or t else '—'
  ax.text(i,-.257,lab,transform=ax.get_xaxis_transform(),ha='center',size=8.5)
  if t in q.index and q.loc[t,'FDR']<.05:
   ax.text(i-.22,.965,'★',ha='center',va='top',size=14,color='#bd7700',transform=ax.get_xaxis_transform())
 if len(d)<3:
  ax.axvspan(1.5,3.33,color='#eff3f6')
  ax.text(2.43,.5,'No estimate',ha='center',transform=ax.get_xaxis_transform(),size=9)
fig.text(.03,.023,'C–G   Log₂ levels relative to NR at W0. Counts show observed R/NR samples.     H–N   Log₂ changes from each group’s W0 with 95% CIs. Counts show W0 pairs (R/NR).',size=9)
fig.text(.03,.008,'Visits are equally spaced. Axes vary by panel. Kcr estimates are adjusted for parent protein abundance. The gold star in H marks the W12 interaction.',size=9)
pd.DataFrame(out,columns=['Panel','Feature','Group','Week','Reference','Estimate','CI_low','CI_high','N_observed_C_to_G_or_pairs_H_to_N']).to_csv('trajectories.csv',index=False)
for ext in ['pdf','svg','png']:fig.savefig('Fig3.'+ext,dpi=350,bbox_inches='tight',pad_inches=.15)
fig.savefig('preview.png',dpi=90,bbox_inches='tight')
