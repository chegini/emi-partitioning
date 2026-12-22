# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_pdf import PdfPages
import csv,numpy as np
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans'})
def read(file):
 with open(file) as fp:return list(csv.DictReader(fp))
navy='#102f43';grey='#496375';rule='#cddde4';blue='#1e659d';green='#007b6e';rust='#AC4629'
col=[grey,blue,green]
def put(x,y,s,size=11.2,c=navy,b=False,a='left'):
 ax.text(x,y,s,ha=a,va='center',color=c,fontsize=size,weight='bold' if b else 'normal')
def rect(x,y,w,h,c):ax.add_patch(Rectangle((x,y-h/2),w,h,facecolor=c,lw=0))
def line(y):rect(34,y,1332,1.2,rule)
def page(title,subtitle,H):
 global fig,ax
 fig=plt.figure(figsize=(14,H/100));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,1400),ylim=(H,0));ax.axis('off')
 put(34,43,title,21,navy,True);put(34,83,subtitle,12.3,grey)
def save(stem):
 fig.savefig(stem+'.png',dpi=145);fig.savefig(stem+'-preview.png',dpi=70);book.savefig(fig);plt.close(fig)
def head(y,labels):
 for x,t in zip((198,801),labels):
  put(x,y,t,13.4,navy,True)
  for i,s in enumerate(('Tag','Morton','External','vs Morton')):
   put(x+111+i*144,y+35,s,11,col[min(2,i)] if i<3 else navy,True,'right')
 line(y+54)
def row(y,m,seq,formats):
 put(34,y,m.upper()+('*' if m=='pepe' and repaired else ''),11.2,navy,True)
 for x,vs,fmt in zip((198,801),seq,formats):
  for i,v in enumerate(vs):
   put(x+111+i*144,y,format(v,fmt) if v is not None else '—',11.6,col[i],i==2,'right')
  if vs[1] is None:
   put(x+540,y,'—',11,grey,True,'right');continue
  v=100*(vs[2]/vs[1]-1)
  rect(x+440,y,108,27,'#e1f3ed' if v<-.05 else '#f7e6df' if v>.05 else '#f1f4f6')
  put(x+540,y,('0.0%' if abs(v)<.05 else f'{v:+.1f}%'.replace('-','−')),11.1,green if v<-.05 else rust if v>.05 else grey,True,'right')
mesh='pepe rizzo robin kermit gonzo animal rmtest'.split()
repaired=any(Path(m+'/repair.txt').exists() for m in ['pepe','pepe_H10'])
note='* PEPE uses one paired group per rank after correcting empty ranks. Its row is a control.' if repaired else 'PEPE uses the first tested seed with all ten ranks occupied.'
data={(i['mesh'],i['case'],i['mode']):i for i in read('solves.csv')}
with PdfPages('Partition_comparison.pdf') as book:
 for stem,title,keys,labels,formats in [
 ('Communication','How much data did the MPI ranks exchange?',('all_MiB','max_scatter_s'),('PETSc message volume across ranks (MiB)','Longest accumulated scatter time (s)'),(',.1f','.3f')),
 ('Performance','Peak memory and runtime with external partitioning',('peak_MiB','wall_s'),('Highest peak RSS per rank (MiB)','Wall time including setup and output (s)'),(',.1f','.2f'))]:
  page(title,'openCARP  ·  PETSc  ·  10 local MPI ranks  ·  Two 10 µs steps  ·  External partition generated with Xavier Muller’s PT-SCOTCH code',1080)
  head(130,labels);y=211
  for c,lab in [('p1','P1 on the original mesh'),('aamf','Adaptive P2, matrix-free on the original mesh'),('cmf','Adaptive P2, matrix-free on the coarsened mesh')]:
   put(34,y,lab,12.6,blue,True);y+=36
   for m in mesh:
    if not all((m,c,o) in data for o in ('tag','ext')):continue
    row(y,m,[[float(data[m,c,o][key]) if (m,c,o) in data else None for o in ('tag','bal','ext')] for key in keys],formats)
    y+=35
   line(y-11);y+=16
  put(34,965,'The last column of each panel gives the change from Morton to external partitioning. RMTEST’s Morton solve hit the swap limit.',11.4,navy,True)
  put(34,1003,note,11.4,grey)
  put(34,1040,'PETSc reports logged payload. Scatter includes packing, local copies and waiting. One run per case on one machine.' if stem=='Communication' else 'One run per case. Memory pressure affects RSS and timings. External map generation is excluded from wall time.',11.4,grey)
  save(stem)
 if Path('halo3.csv').exists():
  page('Exchanging shared extracellular vertex values','Isolated MPI experiment  ·  10 local ranks  ·  12 blocks of 40 exchanges per method  ·  Original meshes',690)
  head(138,['Aggregate payload per exchange (KiB)','Median time per exchange (µs)'])
  for j,h in enumerate(read('halo.csv')):
   row(230+j*44,h['mesh'],[[float(h[o+'_'+k]) for o in ('tag','morton','external')] for k in ('KiB','us')],(',.1f',',.2f'))
  line(526)
  put(34,561,'Each shared bath vertex sends one double from the lowest participating rank to each other participating rank.',11.7,navy,True)
  put(34,601,'This isolates one communication step. It excludes packing, Krylov reductions, solver setup and communication between nodes.',11.4,grey)
  put(34,641,note,11.4,grey)
  save('Halo')
 rows={r['mesh']:r for r in read('maps.csv')}
 geom=read('../geometry.csv')
 halo={r['mesh']:r for r in read('halo.csv')}
 fig=plt.figure(figsize=(14,7.3))
 fig.text(.035,.925,'Element balance and communication on seven EMI meshes',fontsize=20,color=navy,weight='bold')
 fig.text(.035,.87,'10 local MPI ranks   ·   Original meshes   ·   Lower values are preferable in both panels',fontsize=12,color=grey)
 from matplotlib.lines import Line2D
 colors=['#8198a8','#2165a0','#008271']
 fig.legend(handles=[Line2D([0],[0],color=c,lw=7,label=l) for c,l in zip(colors,['Tag partition','Morton','External PT-SCOTCH*'])],frameon=False,ncol=3,loc='upper left',bbox_to_anchor=(.028,.845),fontsize=12)
 axs=[fig.add_axes([.12,.195,.345,.525]),fig.add_axes([.57,.195,.37,.525])]
 for ax,title in zip(axs,['Heaviest rank above the mean (%)','Shared bath payload per exchange (KiB)']):
  ax.set_title(title,loc='left',fontsize=13.2,weight='bold',color=navy,pad=14)
  ax.set_yticks(range(7),[m.upper()+('*' if m=='pepe' else '') for m in mesh],color=navy,fontsize=10.6)
  ax.set_ylim(6.6,-.6);ax.tick_params(length=0,pad=9)
  ax.grid(axis='x',color='#d9e3ea',linewidth=.75);ax.set_axisbelow(True)
  for s in ax.spines.values():s.set_visible(False)
  ax.tick_params(axis='x',colors=grey)
 for i,kind in enumerate(('tag','morton','external')):
  x=[100*(10*float(r['tag_max' if i==0 else 'bal_max'] if i!=2 else rows[r['mesh']]['max_load'])/float(r['tets'])-1) for r in geom]
  y=[float(halo[m][kind+'_KiB']) for m in mesh]
  for j,values in enumerate([x,y]):
   ax=axs[j];pos=np.arange(7)+(i-1)*.255
   ax.barh(pos,values,height=.195,color=colors[i],zorder=3)
   ax.scatter(values,pos,s=22,color=colors[i],zorder=4,edgecolor='white',linewidth=.45,clip_on=False)
   if i==2:
    for yy,xx in zip(pos,values):
     ax.annotate(f'{xx:.2f}%' if j==0 else f'{xx:,.1f}',(xx,yy),xytext=(7,-4),textcoords='offset points',color=green,fontsize=9.6,weight='bold')
 axs[0].set_xlim(0,218);axs[0].set_xticks([0,50,100,150,200])
 axs[1].set_xlim(0,8000);axs[1].set_xticks([0,2000,4000,6000,8000])
 fig.text(.035,.089,'Morton keeps the largest rank within 0.01% of the mean. External maps exchange fewer bath values than Morton.',fontsize=11.4,color=navy,weight='bold')
 fig.text(.035,.043,note+'  Payload covers a single exchange of shared bath vertices.',fontsize=10.9,color=grey)
 save('Balance')
