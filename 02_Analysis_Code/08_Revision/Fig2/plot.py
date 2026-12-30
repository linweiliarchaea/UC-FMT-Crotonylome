import pandas as pd,numpy as np,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import false_discovery_control
from PIL import Image
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'axes.edgecolor':'#596779','text.color':'#182d42','xtick.color':'#445568','ytick.color':'#445568','xtick.major.size':3,'ytick.major.size':3})
d=pd.read_csv('limma_RNR.csv',low_memory=False)
s=np.log2(1.5);t=-np.log10(.05)
blue,red,gray='#1667c2','#e12c39','#aebac6'
fig=plt.figure(figsize=(13,8.6))
labels=[];counts=[];data=[]
for i,kind in enumerate(['protein','Kcr']):
 top=[.958,.518][i]
 fig.text(.031,top,['Microbial proteins','Microbial Kcr sites'][i],fontsize=15,weight='bold')
 fig.add_artist(Line2D([.224,.981],[top+.007]*2,color='#c3d0da',lw=1,transform=fig.transFigure))
 for j,w in enumerate([0,1,8,12]):
  a=fig.add_axes([.058+j*.24,top-.379,.204,.278])
  L='ABCDEFGH'[4*i+j];q=d[(d.dataset=='microbiome_'+kind)&(d.Contrast=='R_vs_NR_W'+str(w))].copy()
  x=q.log2FC;y=-np.log10(q['P.Value'])
  assert np.allclose(false_discovery_control(q['P.Value']),q.FDR)
  hit=(q['P.Value']<.05)&(abs(x)>=s);bh=hit&(q.FDR<.05)
  assert (bh==q.Significant).all()
  q['panel']=L;q['nominal_hit']=hit;q['label']=''
  lo=sum(hit&(x<0));hi=sum(hit&(x>0))
  counts.append([L,kind,w,len(q),lo,hi,sum(bh)])
  a.set(xlim=(-7,7),ylim=(-.07,6 if not i else 3.8),xticks=[-6,-3,0,3,6],yticks=range(7 if not i else 4))
  if not j:a.set_ylabel('−log₁₀ (raw P)',fontsize=11)
  T=a.transAxes
  a.text(-.14,1.19,L,weight='bold',fontsize=14,transform=T)
  a.text(.49,1.19,'Baseline' if not w else 'Week '+str(w),fontsize=12,weight='bold',ha='center',transform=T)
  for xx,txt,col in [(.02,f'↓ {lo}',blue),(.97,f'↑ {hi}',red)]:
   a.text(xx,1.052,txt,color=col,transform=T,ha='center' if xx==.5 else ('left' if xx<.5 else 'right'),weight='normal' if xx==.5 else 'bold',fontsize=10.5)
  for v in [-s,s]:a.axvline(v,color='#8895a2',lw=.7,ls=(0,(3,3)),zorder=0)
  a.axhline(t,color='#798697',lw=.8,ls=(0,(3,3)),zorder=0)
  a.scatter(x[~hit],y[~hit],s=[7,18][i],color=gray,alpha=[.5,.82][i],lw=0)
  num=0
  for side,col in [(-1,blue),(1,red)]:
   k=hit&(side*x>0)
   a.scatter(x[k&~bh],y[k&~bh],s=[12,23][i],color=col,alpha=.85,lw=0)
   ids=q[k].nsmallest(3,'P.Value').index
   for rank,idx in enumerate(ids):
    num+=1;pos=(x[idx],y[idx]);m='D' if bh[idx] else 'o'
    a.scatter(*pos,s=66 if bh[idx] else 26,marker=m,facecolor=col,edgecolor='#141d2a' if bh[idx] else 'white',lw=1.35 if bh[idx] else .7,zorder=6)
    if not i:
     dest=([(-1.85,4.97),(-5.75,4.38),(-1.35,3.78)],[(2.65,5.59),(1.12,4.37),(5.75,3.86)])[side>0][rank]
     if j==0 and side>0:dest=[(4.5,5.36),(2.7,4.12),(1.25,3.38)][rank]
     if j==2 and side>0:dest=[(2.25,4.95),(5.95,4.24),(4.45,3.67)][rank]
     if j==3 and side>0:dest=[(1.2,4.87),(5.55,4.2),(3.06,3.64)][rank]
    else:dest=([(-1.1,2.57),(-4.9,2.03)],[(3.55,2.53) if j!=2 else (3.25,3.27)])[side>0][rank]
    a.annotate(str(num),pos,xytext=dest,ha='center',va='center',color='white',weight='bold',fontsize=8.8,bbox=dict(boxstyle='circle,pad=.22',fc=col,ec='none'),arrowprops=dict(arrowstyle='-',color=col,lw=.76,shrinkB=2,shrinkA=0),zorder=5)
    q.loc[idx,'label']=L+str(num)
  labels.append(q[q.label!=''].sort_values('label'));data.append(q)
keys=[Line2D([],[],ls='',marker=m,color=c,markeredgecolor='black' if m=='D' else c,ms=7,label=l) for m,c,l in [('o',red,'Higher in R'),('o',blue,'Lower in R'),('o',gray,'Other'),('D',red,'BH FDR < 0.05')]]
fig.text(.52,.061,'log₂ fold change (R / NR)',fontsize=11,ha='center')
fig.legend(handles=keys,ncol=4,loc='center',bbox_to_anchor=(.52,.028),frameon=False,fontsize=10,handletextpad=.3)
pd.concat(labels)[['label','Feature','Contrast','log2FC','P.Value','FDR','CI_low','CI_high']].to_csv('labels.csv',index=False);pd.concat(data).to_csv('plotted.csv',index=False)
pd.DataFrame(counts,columns=['panel','type','week','tested','lower','higher','BH']).to_csv('counts.csv',index=False)
fig.savefig('preview.png',dpi=105)
for ext in ['pdf','svg','png']:fig.savefig('Fig2.'+ext,dpi=300)
