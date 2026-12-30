from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ink='#182d42'; red='#bd3744'; blue='#2065a1';gray='#aebac6';gold='#ffc743'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'axes.edgecolor':'#596779','text.color':ink,'axes.labelcolor':ink,'xtick.color':'#445568','ytick.color':'#445568','xtick.major.size':3,'ytick.major.size':3})
a=pd.read_csv('W12.csv').merge(pd.read_csv('annotations.csv'),how='left',on='Feature',validate='1:1')
assert np.allclose(a.R_change-a.NR_change,a.log2FC)
assert a.Contrast.eq('DID_W12_vs_W0').all()
a['DID']=a.log2FC
a['screen']=(a['P.Value']<.05)&(a.DID.abs()>=np.log2(1.5))
a['BH']=a.FDR<.05
a['sign']=np.sign(a.DID)*a.screen
a['labeled']=a.Label.notna()
a.to_csv('Fig4_data.csv',index=False,encoding='utf-8-sig')
a[a.labeled].to_csv('Fig4_labels.csv',index=False,encoding='utf-8-sig')
fig,axes=plt.subplots(2,2,figsize=(14,14.8))
fig.subplots_adjust(left=.073,right=.98,bottom=.129,top=.94,wspace=.19,hspace=.31)
rows=[]
for ax,letter,ds,name,L,step in zip(axes.flat,'ABCD',['microbiome_Kcr','host_Kcr','microbiome_protein','host_protein'],['Microbial Kcr sites','Host Kcr sites','Microbial proteins','Host proteins'],[2,2.6,8,4],[1,1,2,1]):
 x=a[a.dataset==ds].set_index('Feature')
 assert x[['R_change','NR_change']].abs().max().max()<L
 ax.set(xlim=(-L,L),ylim=(-L,L),xticks=np.arange(-int(L),int(L)+1,step),yticks=np.arange(-int(L),int(L)+1,step),aspect='equal')
 ax.set_xlabel('Responders  ·  log₂ change',labelpad=6,fontsize=12)
 ax.set_ylabel('Non-responders  ·  log₂ change',labelpad=6,fontsize=12)
 ax.text(-.10,1.074,letter,transform=ax.transAxes,weight='bold',size=19)
 ax.text(0,1.074,name,transform=ax.transAxes,weight='bold',size=16)
 n=[len(x),sum(x.sign>0),sum(x.sign<0),sum(x.BH)]
 rows.append([letter,name,*n])
 for loc,s,col in zip([0,.28,.54,.8],[f'{n[0]:,} tested',f'{n[1]} positive',f'{n[2]} negative',f'{n[3]} FDR'],[ink,red,blue,'#946200']):
  ax.text(loc,1.022,s,size=11,color=col,transform=ax.transAxes,weight='bold')
 ax.axhline(0,color='#c6d1dc',lw=.9,zorder=0);ax.axvline(0,color='#c6d1dc',lw=.9,zorder=0)
 ax.plot([-L,L],[-L,L],ls='--',color='#8192a2',lw=1,zorder=0)
 for sign,col in [(0,gray),(1,red),(-1,blue)]:
  j=x[(x.sign==sign)&~x.BH]
  ax.scatter(j.R_change,j.NR_change,s=(13 if sign==0 else 33) if letter=='C' else (40 if sign==0 else 58),c=col,alpha=(.42 if letter in 'CD' else .8) if sign==0 else .88,edgecolors='white',linewidths=.28,zorder=1 if sign==0 else 2)
 for line in open('labels.txt'):
  f,lab,u,v=line.strip().split('|')
  if f not in x.index:continue
  b=x.loc[f];u=float(u);v=float(v)
  assert lab==b.Label and b.screen
  color=('#906000' if b.BH else red if b.sign==1 else blue if b.sign==-1 else '#41576a')
  point=(b.R_change,b.NR_change)
  ax.scatter(*point,marker='*' if b.BH else 'o',s=330 if b.BH else 59,facecolor=gold if b.BH else color,edgecolor='#825200' if b.BH else 'white',linewidth=1,zorder=6)
  ax.annotate('',xy=point,xytext=(u+({'MH0374_GL0017963':.20,'MH0193_GL0184401':.27,'MH0193_GL0084818':.26,'O2.UC55-0_GL0098417':.15,'P0DOX8':.105,'P09093_K128':.09,'MH0316_GL0192355':.012,'MH0251_GL0179091':.145}.get(f,.025)),v-.01),textcoords='axes fraction',arrowprops=dict(arrowstyle='-',lw=.85,color=color,alpha=.86,shrinkA=0,shrinkB=4),zorder=3)
  for offset,txt,sz,weight,c in [(.007,lab,10.3,'bold',color),(-.026,f,9.6,'normal',ink)]:
   ax.text(u,v+offset,txt,transform=ax.transAxes,size=sz,weight=weight,color=c,zorder=5,bbox=dict(fc='white',ec='none',pad=.55,alpha=.94))
pd.DataFrame(rows,columns=['Panel','Class','Tested','Positive','Negative','BH']).to_csv('counts.csv',index=False)
print(rows)
h=[Line2D([],[],marker=m,color=c,ls='',ms=s,markeredgecolor='#926300' if m=='*' else c) for c,m,s in [(red,'o',9),(blue,'o',9),(gray,'o',9),(gold,'*',15)]]
h.append(Line2D([],[],color='#8192a2',ls='--'))
fig.legend(h,['Positive DID','Negative DID','Screen not met','BH FDR < 0.05','Equal change'],ncol=5,frameon=False,loc='center',bbox_to_anchor=(.51,.063),fontsize=12)
fig.text(.51,.036,'W12 vs W0    ·    DID = change in responders − change in non-responders    ·    Screen  P < 0.05 and |DID| ≥ log₂(1.5)',ha='center',size=11.7)
fig.text(.51,.012,'★   Rubrerythrin family (MH0422_GL0130076)     DID +8.68     Paired patients (R/NR) 1/2',ha='center',size=11.4,color='#885800',weight='bold')
for ext in ['svg','pdf','png']:fig.savefig('Fig4.'+ext,dpi=350,bbox_inches='tight')
fig.savefig('preview.png',dpi=96,bbox_inches='tight')
