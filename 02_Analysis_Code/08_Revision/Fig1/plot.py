import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch,Circle,Rectangle
from matplotlib.ticker import StrMethodFormatter
from matplotlib.transforms import Bbox
red,blue,ink,muted,teal='#bd3744','#2065a1','#182d42','#435e72','#11776f'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9aaeba','xtick.color':muted,'ytick.color':muted,'xtick.major.size':0,'ytick.major.size':0,'svg.fonttype':'none','pdf.fonttype':42})
fig=plt.figure(figsize=(13.2,15))
m,v,p,d,q=[pd.read_csv(f+'.csv') for f in ['samples','visits','paired','pooled','tests']]
G=['Responder','Non-responder'];colors=[red,blue]
def txt(x,y,s,z=12,b=False,c=ink,ha='left'):
 fig.text(x,y,s,size=z,weight='bold' if b else 'normal',color=c,ha=ha,va='center')
def head(x,y,k,t):
 txt(x,y,k,18,True);txt(x+.032,y,t,14,True)
def axis(l,b,w,h):
 a=fig.add_axes([l,b,w,h]);a.grid(axis='y',lw=.65,color='#dfe7ec');a.set_axisbelow(True);a.tick_params(pad=6);return a
head(.022,.977,'A','Study design and paired mass spectrometry measurements')
txt(.667,.976,'●  Responders (R)',11,True,red);txt(.813,.976,'■  Non-responders (NR)',11,True,blue)
a=fig.add_axes([.02,.79,.96,.164]);a.set(xlim=(0,100),ylim=(0,19.4));a.axis('off')
def t(x,y,s,sz=11,b=False,c=ink,ha='center'):
 a.text(x,y,s,ha=ha,va='center',color=c,weight='bold' if b else 'normal',size=sz)
def box(x,y,w,h,fc):
 a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08,rounding_size=0.7',lw=0,fc=fc))
def arr(x,y,u,v):
 a.annotate('',xy=(u,v),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',color=muted,lw=1.3,mutation_scale=12))
box(.1,.45,44.8,18.5,'#f0f5f8')
t(1.4,16.9,'23 patients with ulcerative colitis',13,True,ink,'left')
t(1.4,14.55,'Groups defined by steroid-free clinical remission at W12',10.3,False,muted,'left')
for j,(xx,w) in enumerate(zip([17.7,25.7,33.7,41.5],[0,1,8,12])):
 t(xx,11.55,'W'+str(w),11,True)
 a.plot([xx,xx],[9.83,9.83],'o',c=teal,ms=7,zorder=4)
 for i,g in enumerate(G):t(xx,7.55-i*2.65,str(len(m[(m.week==w)&(m.Response==g)])),12,True,colors[i])
a.plot([17.7,41.5],[9.83]*2,c=teal,lw=1.4)
t(21.7,11.55,'FMT',9,True,teal);a.plot(21.7,9.83,'v',color=teal,ms=7)
t(1.4,11.55,'Stool samples',11,True,ink,'left')
for i,s in enumerate(['R   (n = 13)','NR (n = 10)']):t(1.4,7.55-i*2.65,s,11,True,colors[i],'left')
t(1.4,2.1,'87 samples   •   18 patients with W0 and W12 samples',10.6,True,ink,'left')
arr(45.1,9.7,48,9.7)
box(48,4.5,13.3,10.4,'#e3f3ef')
for i in range(3):
 x=51.65+3*i
 a.plot([x-.95,x-.95,x,x+.95,x+.95],[13,10.45,9.5,10.45,13],color=teal,lw=1.5)
 a.plot([x-1.12,x+1.12],[13.35]*2,c=teal,lw=2.4)
 a.fill_between([x-.78,x,x+.78],[10.55,9.8,10.55],11.55,color='#6bc3b2')
t(54.65,7.75,'Extraction',10.6,True);t(54.65,6.03,'and digestion',10.6,True)
a.plot([61.4,63.45,63.45],[9.7,9.7,14.4],c=muted,lw=1.3);a.plot([63.45]*2,[9.7,5],c=muted,lw=1.3)
for y,label,sub in [(14.4,'Metaproteome','Protein profiling'),(5,'Crotonylome','Anti-Kcr enrichment')]:
 arr(63.3,y,65.4,y);box(65.45,y-3.2,16.75,6.4,'#edf3f7')
 t(73.82,y+.98,label,11,True);t(73.82,y-1.05,sub,10.2,False,muted)
 arr(82.3,y,85,y);box(85.15,y-3.2,14.65,6.4,'#e3f3ef')
 xx=np.linspace(86.7,98.2,24);a.vlines(xx,y-.35,y-.35+np.random.default_rng(int(y)).uniform(.15,2.8,len(xx)),lw=1.5,color=teal)
 t(92.48,y-1.8,'87 LC–MS/MS files',9.6,True)
t(82.5,9.7,'Linked by sample ID',10.1,True,teal)
rng=np.random.default_rng(128)
for j,(f,title,top) in enumerate([('protein','Proteins per sample',9000),('Kcr','Kcr sites per sample',2500)]):
 l=.085+.49*j;head(l-.063,.758,'BC'[j],title)
 ax=axis(l,.564,.388,.164)
 ax.set(xlim=(-.52,3.52),ylim=(0,top*1.05),ylabel='Number of '+('proteins' if not j else 'Kcr sites'))
 ax.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
 ax.set_yticks(np.arange(0,top+1,2000 if not j else 500))
 for i,w in enumerate([0,1,8,12]):
  for h,g in enumerate(G):
   y=m[(m.Response==g)&(m.week==w)][f].values
   x=i+(h-.5)*.39;c=colors[h]
   ax.boxplot(y,positions=[x],widths=.29,showfliers=False,patch_artist=True,manage_ticks=False,boxprops=dict(facecolor=c+'13',edgecolor=c),medianprops=dict(color=c,lw=2),whiskerprops=dict(color=c),capprops=dict(color=c))
   ax.scatter(x+rng.uniform(-.10,.10,len(y)),y,c=c,edgecolors='white',lw=.55,s=27,alpha=.88,marker='os'[h],zorder=4)
   z=v[(v.Response==g)&(v.Week==w)&(v.Feature==f)].iloc[0]
   ax.errorbar(x+.147,z.Mean,yerr=z.High-z.Mean,fmt='D',ms=4.2,mfc='white',mec=ink,c=ink,capsize=2.2,lw=1.1,zorder=5)
 ax.set_xticks(range(4),['W0','W1','W8','W12'])
 r=q[(q.Family=='Visit')&(q.Target==f)].iloc[-1]
 txt(l+.388,.758,f'W12   raw P = {r.P:.3f}',11,True,muted,'right')
txt(.5,.524,'Points show individual samples. Boxes show medians and interquartile ranges. Open diamonds and bars show means and 95% CIs.',11,False,muted,'center')
for j,z in enumerate(d[d.Pool=='All available'].itertuples()):
 l=.016+.244*j;c=colors[j%2];tag=['R','NR'][j%2]
 txt(l+.007,.485,'DEFG'[j],17,True);txt(l+.036,.485,('Proteins' if j<2 else 'Kcr sites')+'  ·  '+tag,13,True,c)
 a=fig.add_axes([l,.335,.234,.135]);a.set(xlim=(-1.67,1.67),ylim=(-1.09,1.1),aspect='equal');a.axis('off')
 for x,lab,nn,alpha in [(-.6,'W0',z.N0,.09),(.6,'W12',z.N12,.20)]:
  a.add_patch(Circle((x,-.11),.93,fc=mpl.colors.to_rgba(c,alpha),ec=c,lw=1.3))
  a.text(x*1.39,.975,lab+f' (n = {nn})',ha='center',size=10.5,weight='bold',color=muted)
 for x,val in zip([-.908,0,.908],[z.Only0,z.Shared,z.Only12]):a.text(x,-.11,f'{val:,}',ha='center',va='center',weight='bold',size=11.8,color=ink)
txt(.5,.318,'Pooled detections across all available samples at each visit. The intersection counts features observed at both visits.',11,False,muted,'center')
head(.022,.28,'H','Within-patient overlap between W0 and W12')
txt(.977,.28,'18 paired patients   ·   10 R and 8 NR',11,True,muted,'right')
for j,(metric,limit) in enumerate([('Retention',100),('Jaccard',65)]):
 l=.082+.49*j
 ax=axis(l,.064,.39,.161);ax.set(xlim=(-.4,3.4),ylim=(0,limit),ylabel=['Baseline retention (%)','Jaccard similarity (%)'][j])
 ax.set_yticks(np.arange(0,limit+1,20 if not j else 10))
 ax.set_xticks([0,1,2,3],['Proteins','Kcr sites']*2)
 ax.axvline(1.5,lw=.8,color='#bccbd4')
 for h,g in enumerate(G):
  y=p[p.Response==g].pivot(index='Patient',columns='Feature',values=metric)[['protein','Kcr']]
  xx=np.array([0,1])+2*h;c=colors[h]
  for pair in y.values:ax.plot(xx,pair,'-o' if not h else '-s',color=c,lw=1.25,alpha=.65,ms=5.1,markeredgecolor='white',mew=.45)
  for x,u in zip(xx,y.median()):ax.plot([x-.127,x+.127],[u,u],lw=2.7,c=ink,zorder=5)
  stat=q[(q.Family=='Within_overlap')&(q.Comparison==metric)&(q.Target==g)].iloc[0]
  ax.text(xx.mean(),limit*.953,('R' if not h else 'NR')+f'   BH P = {stat.BH:.4f}',ha='center',color=c,weight='bold',size=11)
txt(.5,.019,'Each line links the same patient’s protein and Kcr measurements. Dark bars show medians. Paired Wilcoxon tests were adjusted across four comparisons.',10.7,False,muted,'center')
for ext in ['pdf','svg','png']:fig.savefig('Fig1.'+ext,dpi=320)
for ext in ['pdf','svg','png']:fig.savefig('Fig1A.'+ext,dpi=300,bbox_inches=Bbox.from_extents(.1,11.8,13.1,14.98))
fig.savefig('preview.png',dpi=105)
plt.close(fig)
fig=plt.figure(figsize=(12.2,5.2))
for j,(f,title,top) in enumerate([('protein','Protein counts',9200),('Kcr','Kcr site counts',2000)]):
 l=.078+.49*j
 ax=axis(l,.19,.392,.62)
 ax.set(xlim=(-.45,3.45),ylim=(0,top),ylabel='Features per sample')
 ax.set_xticks(range(4),['W0','W12']*2)
 ax.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
 ax.axvline(1.5,c='#bfccd6',lw=.8)
 for h,g in enumerate(G):
  y=p[(p.Response==g)&(p.Feature==f)][['W0','W12']]
  xx=np.array([0,1])+2*h;c=colors[h]
  for pair in y.values:ax.plot(xx,pair,'-o' if not h else '-s',color=c,lw=1.3,alpha=.7,ms=5.4,markeredgecolor='white',mew=.4)
  for x,u in zip(xx,y.median()):ax.plot([x-.13,x+.13],[u,u],lw=2.7,c=ink,zorder=5)
  stat=q[(q.Family=='Within_count')&(q.Comparison==g)&(q.Target==f)].iloc[0]
  ax.text(xx.mean(),top*1.04,('R (10)' if not h else 'NR (8)')+f'   BH P = {stat.BH:.3f}',ha='center',color=c,weight='bold',size=11)
 stat=q[(q.Family=='Change_between')&(q.Target==f)].iloc[0]
 txt(l,.944,title,14,True);txt(l+.395,.944,f'ΔR vs ΔNR   BH P = {stat.BH:.3f}',11,True,muted,'right')
txt(.5,.066,'Each line represents one patient. Dark bars indicate medians. Within-group and between-group tests were adjusted separately.',11,False,muted,'center')
for ext in ['pdf','svg','png']:fig.savefig('Paired_counts.'+ext,dpi=300)
