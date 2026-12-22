# SPDX-License-Identifier: Apache-2.0
"""Generate compact comparison and package, with no mesh files or solver binaries."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from compare import read,M,write,compare
import statistics as st
from zipfile import ZipFile,ZIP_DEFLATED
import sys
final='final' in sys.argv
if 'saved' in sys.argv:
 final=True
 rows=read('paired_results.csv')
 for r in rows:
  for k in ['peak_MiB','wall_s','all_MiB']:
   r['pct_'+k]=float(r['pct_'+k])
elif final: rows=compare(final=True)
else: rows=compare()
if not rows: raise SystemExit
metrics=['peak_MiB','wall_s','all_MiB']
def med(r,k):return st.median(float(x['pct_'+k]) for x in r)
old=read('../comparison_best.csv')
assert len(old)==12
if final and 'saved' not in sys.argv:
 assert [(r['mesh'],r['case']) for r in rows]==[(r['mesh'],r['case']) for r in old]
 geom=[r for m in M for r in read(m+'/metrics.csv')]
 write('geometry_v2.csv',geom)
 for r in rows:
  for a,b in [('pt','PT'),('v2','v2')]:
   g=next(z for z in geom if z['mesh']==r['mesh'] and z['map']==b)
   assert r[a+'_max_tets']==int(g['peak_tets'])
   if r[a+'_peak_faces']!=int(g['peak_faces']):print('face check',r['mesh'],r[a+'_peak_faces'],g)
 summary=[dict(measure=k,earlier_median_pct=med(old,k),paired_median_pct=med(rows,k),lower=sum(r['pct_'+k]<0 for r in rows),n=len(rows)) for k in metrics]
 write('summary.csv',summary)
def pc(z):return f'{z:+.2f}%'.replace('-','−')
navy='#102f43';grey='#496375';rule='#dce6ea';green='#00776b';rust='#ad4428'
fig=plt.figure(figsize=(14,9.2));ax=fig.add_axes([0,0,1,1])
ax.set(xlim=(0,1400),ylim=(920,0));ax.axis('off')
def text(x,y,s,size=12,c=navy,b=False,a='left'):
 ax.text(x,y,s,ha=a,va='center',color=c,fontsize=size,weight='bold' if b else 'normal')
def rect(x,y,w,h,c):ax.add_patch(Rectangle((x,y-h/2),w,h,facecolor=c,lw=0))
def line(y):rect(34,y,1332,1.3,rule)
text(34,40,'Balancing volume and interface work in EMI',21,b=True)
text(34,84,'Change relative to PT-SCOTCH  ·  10 local MPI ranks  ·  PETSc  ·  Two 10 µs steps  ·  Lower values in green',12.6,grey)
labels=['Peak rank RSS','Elapsed time','PETSc payload']
def label(i,k):
 x=455+342*i
 text(x,142,labels[i],13.5,navy,True,'center')
 text(x,172,'−'+str(scales[i])+'%',9.8,grey,False,'right')
 text(x+106,172,'0',9.8,grey,False,'center')
 text(x+212,172,'+'+str(scales[i])+'%',9.8,grey)
scales=[max(5,int(max(abs(r['pct_'+k]) for r in rows)//5+1)*5) for k in metrics]
text(34,154,'Mesh',12.6,b=True);text(195,154,'Solver',12.6,b=True)
for i,k in enumerate(metrics):label(i,k)
line(192)
for idx,r in enumerate(rows):
 y=219+idx*36
 if idx%2==0:text(34,y,r['mesh'].upper(),11.4,b=True)
 text(195,y,'P1' if r['case']=='p1' else 'Adaptive P2',11.4)
 for j,k in enumerate(metrics):
  value=r['pct_'+k];x=455+342*j;w=value*106/scales[j]
  col=green if value<0 else rust
  rect(x,y,212,1,rule);rect(x+106+min(0,w),y,abs(w),13,col);rect(x+105.5,y,1,25,grey)
  text(x-14,y,pc(value),11.5,col,True,'right')
 if idx%2==1:line(y+18)
if final:
 for j,(label1,data) in enumerate([('Current median',rows),('Earlier median',old)]):
  y=659+40*j
  text(34,y,label1,12.5,b=True)
  for i,k in enumerate(metrics):
   value=med(data,k);text(455+342*i,y,pc(value),13,green if value<0 else rust,True,'center')
else:text(34,670,'Incomplete run',13,b=True)
line(730)
text(34,764,'Each median gives equal weight to all 12 mesh and solver pairs. Adaptive P2 uses matrix-free quadratic terms.',11.6,b=True)
text(34,805,'Both maps use whole tags. The PT-SCOTCH reference minimizes shared bath vertex copies among 96 trials within the load cap.',11.2,grey)
text(34,841,'Elapsed time includes setup and output. PETSc bytes exclude unlogged traffic. Offline partition generation is excluded.',11.2,grey)
text(34,877,'One fresh run per map and case. Small changes may reflect run order, system load or swap. The earlier series used separate runs.',11.2,grey)
fig.savefig('Comparison.png' if final else 'preview.png',dpi=150 if final else 75)
plt.close(fig)
if final and 'saved' not in sys.argv:
 with ZipFile('Maps_10r.zip','w',compression=ZIP_DEFLATED) as z:
  for mesh in M:
   f=Path(mesh)/((Path(mesh)/'name').read_text().strip()+'.part')
   assert f.is_file() and not f.is_symlink()
   z.write(f)
 with ZipFile('Maps_10r.zip') as z:assert z.testzip() is None and len(z.namelist())==6
