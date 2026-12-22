# SPDX-License-Identifier: Apache-2.0
from summary import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans'})
navy='#102f43';grey='#496375';rule='#cddde4';blue='#1e659d';green='#007b6e';rust='#aa4427'
def txt(x,y,s,size=11.2,c=navy,b=False,a='left'):
 ax.text(x,y,s,ha=a,va='center',color=c,fontsize=size,weight='bold' if b else 'normal')
def rect(x,y,w,h,c):ax.add_patch(Rectangle((x,y-h/2),w,h,facecolor=c,lw=0))
def line(y):rect(34,y,1332,1.3,rule)
def page(title,sub,h):
 global fig,ax
 fig=plt.figure(figsize=(14,h/100));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,1400),ylim=(h,0));ax.axis('off')
 txt(34,42,title,21,navy,True);txt(34,85,sub,12.5,grey)
def save(name):
 fig.savefig(name+'.png',dpi=150);fig.savefig(name+'_small.png',dpi=80);book.savefig(fig);plt.close(fig)
def val(x,y,v,highlight=True):
 if highlight:rect(x-91,y,100,29,'#e1f3ed' if v<0 else '#f7e6df')
 txt(x,y,('%+.1f%%'%v).replace('-','−'),11.8,green if v<0 else rust,True,'right')
def num(x,y,v,dig=1,color=navy,b=False):
 txt(x,y,f'{v:,.{dig}f}',11.6,color,b,'right')
def headers(xs,names,y):
 for x,name in zip(xs,names):txt(x,y,name,11.3,grey,True,'right')
 line(y+22)
geo={(r['mesh'],r['mode']):r for r in read('geometry.csv')}
results=read('comparison.csv')
with PdfPages('Morton_refinement.pdf') as book:
 page('How much traffic did the refined partition save?','PETSc  ·  10 local MPI ranks  ·  Two 10 µs steps  ·  Original meshes  ·  Percentage changes relative to the original Morton map',860)
 txt(34,144,'Aggregate PETSc payload (MiB)',14,blue,True)
 txt(820,144,'Change from Morton',14,blue,True)
 headers([629,761,910,1050,1203,1350],['Morton','Refined','Payload','Scatter time','Peak RSS','Wall time'],184)
 for c,lab,y in [('p1','P1',232),('aamf','Adaptive P2, matrix-free',515)]:
  txt(34,y,lab,13,blue,True)
  for j,m in enumerate(meshes):
   r=next((x for x in results if x['mesh']==m and x['case']==c and x['mode']=='opt'),None)
   if not r:continue
   yy=y+43+j*43
   a,b=float(r['baseline_all_MiB']),float(r['all_MiB'])
   txt(34,yy,m.upper(),11.4,navy,True);rect(171,yy,310,16,'#cee0ea');rect(171,yy,310*b/a,16,green)
   num(629,yy,a,1,grey);num(761,yy,b,1,green,True)
   for x,k in zip([910,1050,1203,1350],['all_MiB','max_scatter_s','peak_MiB','wall_s']):val(x,yy,float(r['pct_'+k]),x==910)
  line(y+43*(6 if c=='p1' else 5)-17)
 txt(34,757,'Each pale bar is the Morton payload for that row. The dark segment shows the fraction remaining after refinement.',11.7,navy,True)
 txt(34,793,'Scatter time is the largest accumulated PETSc scatter time on any rank. Peak RSS is the largest process high-water mark.',11.4,grey)
 txt(34,827,'One run per case. Both maps were computed offline. Wall times include setup and output, and exclude partition generation.',11.4,grey)
 save('Solver')
 page('Shared extracellular data on seven meshes','10 MPI ranks  ·  One double per shared bath vertex per additional rank  ·  Percentage changes relative to the original Morton map',815)
 txt(34,143,'Payload per exchange (KiB)',14,blue,True);txt(851,143,'Change after refinement',14,blue,True)
 headers([290,439,615,767,942,1073,1213,1352],['Morton','5% cap','Neighbour','Refined','Payload','P2 edges','MPI time','Max load¹'],186)
 for j,m in enumerate(meshes):
  y=240+54*j;txt(34,y,m.upper(),11.7,navy,True)
  for x,k in zip([290,439,615,767],['morton','tol','near','opt']):num(x,y,float(geo[m,k]['KiB']),1,green if k=='opt' else navy,k=='opt')
  a,b=geo[m,'morton'],geo[m,'opt']
  for x,k in zip([942,1073,1213],['KiB','edge_copies','us']):val(x,y,delta(float(b[k]),float(a[k])),x==942)
  txt(1352,y,f"{float(b['excess_pct']):.2f}%",11.5,navy,True,'right')
 line(605)
 txt(34,647,'¹ The maximum load is the percentage by which the busiest rank exceeds the mean element count after refinement.',11.6,navy,True)
 txt(34,688,'The refined method starts from the lower-payload candidate, then moves boundary patches that remove shared vertex copies.',11.4,grey)
 txt(34,728,'P2 edges count extra copies of all bath edges across ranks. Adaptive simulations activate only a subset of these edges.',11.4,grey)
 txt(34,768,'MPI time covers this exchange alone. Each value uses the median of 14 blocks of 40 exchanges on a single machine.',11.4,grey)
 save('Halo')
 page('When does refining a PT-SCOTCH map help?','Original meshes  ·  10 MPI ranks  ·  External PT-SCOTCH map followed by neighbour refinement only above the 5% load cap',785)
 txt(34,146,'Highest load above the mean',14,blue,True);txt(685,146,'Shared bath payload per exchange (KiB)',14,blue,True)
 headers([324,461,606,820,958,1099,1220,1350],['Tag','External','Hybrid','Tag','Morton','Refined','External','Hybrid'],189)
 for j,m in enumerate(meshes):
  y=243+j*52;txt(34,y,m.upper()+('*' if m=='pepe' else ''),11.7,navy,True)
  for x,k in zip([324,461,606],['tag','ext','hybrid']):
   p=float(geo[m,k]['excess_pct']);txt(x,y,f'{p:.2f}%',11.4,rust if p>5 else green,True,'right')
  for x,k in zip([820,958,1099,1220,1350],['tag','morton','opt','ext','hybrid']):num(x,y,float(geo[m,k]['KiB']),1,navy,k=='hybrid')
 line(594)
 txt(34,633,'On RIZZO, the hybrid lowers the busiest rank from 11.40% to 4.02% above the mean. Payload rises by 5.34%.',11.9,navy,True)
 txt(34,676,'The five larger meshes already meet the 5% cap with PT-SCOTCH. Their hybrid assignments are identical to the external maps.',11.5,grey)
 txt(34,717,'* PEPE uses a corrected control with one paired tag group per rank. The original PT-SCOTCH output left two ranks empty.',11.4,grey)
 save('Hybrid')
