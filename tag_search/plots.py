# SPDX-License-Identifier: Apache-2.0
from audit import *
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
def read(p):
 with open(p) as f:return list(csv.DictReader(f))
def small(x,y,v):
 txt(x,y,f'{float(v):.2f}%',11.4,navy,False,'right')
def bar(x,y,v):
 rect(x,y,180,15,'#e5edf1')
 rect(x,y,abs(v)*9,15,green if v<0 else rust)
def change(x,y,v):
 if abs(v)<.05:txt(x,y,'<0.1%',11.5,grey,True,'right')
 else:val(x,y,v,False)
geo=read('exchange.csv')
sol=[r for r in read('comparison.csv') if r['mode']=='new']
with PdfPages('Tag_partition_study.pdf') as book:
 page('Communication in openCARP with ten MPI ranks','Original meshes  ·  Two 10 µs steps  ·  Changes relative to the original PT-SCOTCH maps  ·  Lower values in green',986)
 txt(34,139,'PETSc payload reduction',14,blue,True)
 txt(461,139,'Total payload (MiB)',14,blue,True)
 txt(873,139,'Other changes',14,blue,True)
 headers([575,706,831,974,1102,1228,1354],['PT-SCOTCH','New map','Change','Messages','Scatter time','Peak RSS','Wall time'],184)
 for c,label,y in [('p1','First-order EMI',230),('aamf','Adaptive P2, matrix-free',540)]:
  txt(34,y,label,13,blue,True)
  for j,r in enumerate(q for q in sol if q['case']==c):
   v=y+42+j*40;txt(34,v,r['mesh'].upper(),11.5,navy,True)
   bar(171,v,float(r['pct_all_MiB']))
   num(575,v,float(r['ext_all_MiB']),1,grey);num(706,v,float(r['all_MiB']),1,navy,True)
   for x,k in zip([831,974,1102,1228,1354],['all_MiB','all_messages','max_scatter_s','peak_MiB','wall_s']):val(x,v,float(r['pct_'+k]),x==831)
  line(y+262)
 txt(34,846,'Each bar shows the reduction in bytes logged by PETSc on a scale from 0 to 20%.',12,navy,True)
 txt(34,884,'The new maps use METIS followed by a search that minimizes copies of shared extracellular vertices. Both methods keep whole tags.',11.3,grey)
 txt(34,921,'Scatter time and peak resident memory are maxima across ranks. Wall time includes setup and output. Partitioning time is excluded.',11.3,grey)
 txt(34,956,'One run per map and case. The RMTEST adaptive reference used swap. Timing and memory changes are preliminary.',11.3,grey)
 save('Solver')
 page('Extracellular data exchanged between ranks','Ten local MPI ranks  ·  One double per extra copy of a shared extracellular vertex  ·  All percentages compare with PT-SCOTCH',797)
 txt(34,137,'Payload per exchange (KiB)',14,blue,True)
 txt(625,137,'Busiest rank above mean',14,blue,True)
 txt(1061,137,'Exchange time (µs)',14,blue,True)
 headers([309,442,558,760,919,1084,1216,1352],['PT-SCOTCH','New map','Change','PT-SCOTCH','New map','PT-SCOTCH','New map','Change'],182)
 for j,r in enumerate(geo):
  y=238+j*56;txt(34,y,r['mesh'].upper(),11.7,navy,True)
  for x,k in [(309,'ext'),(442,'new'),(1084,'old_us'),(1216,'new_us')]:num(x,y,float(r[k]),1 if x<500 else 2,navy,x in (442,1216))
  val(558,y,float(r['change']));change(1352,y,float(r['time_change']))
  for x,k in [(760,'old_load'),(919,'new_load')]:small(x,y,r[k])
 line(563)
 txt(34,605,'Every new map reduces shared data and keeps the maximum tetrahedron count below the original map’s maximum.',11.6,navy,True)
 txt(34,647,'Some ranks have fewer elements than before. The next comparison imposes stricter limits on the entire load distribution.',11.5,grey)
 txt(34,688,'Times are medians of 40 blocks of 100 exchanges with alternating order. Each block uses the slowest rank and excludes packing.',11.5,grey)
 txt(34,729,'This test isolates the vertex exchange. The openCARP measurements on page 1 include other solver traffic.',11.5,grey)
 save('Exchange')
 page('How much does tighter load balance cost?','Original PT-SCOTCH maps compared with the stricter search  ·  Ten MPI ranks  ·  Geometry only',790)
 txt(34,140,'Shared vertex copies',14,blue,True);txt(644,140,'Maximum excess',14,blue,True);txt(1040,140,'Load variation',14,blue,True)
 headers([316,460,580,772,915,1155,1348],['PT-SCOTCH','Stricter','Change','PT-SCOTCH','Stricter','PT-SCOTCH','Stricter'],184)
 rows=read('geometry.csv')
 for j,r in enumerate(geo):
  y=239+j*53;m=r['mesh'];txt(34,y,m.upper(),11.6,navy,True)
  for k,x,u,z in [('ext',316,772,1155),('matched',460,915,1348)]:
   rec=next(t for t in rows if t['mesh']==m and t['mode']==k)
   num(x,y,int(rec['copies']),0,navy,k=='matched');small(u,y,rec['excess']);small(z,y,rec['cv'])
  val(580,y,float(r['balanced_change']))
 line(548)
 txt(34,593,'All six stricter maps reduce shared vertex copies while keeping every rank within the original range of element counts.',11.7,navy,True)
 txt(34,636,'The maximum can exceed the mean by at most 5%. The variation is the standard deviation of rank loads divided by the mean.',11.4,grey)
 txt(34,678,'The stricter maps were scored on mesh geometry only. The PETSc measurements on page 1 use the original upper limit alone.',11.4,grey)
 txt(34,720,'PEPE is excluded because its raw reference left two ranks empty. Ten intact groups on ten nonempty ranks allow only relabelling.',11.4,grey)
 save('Balance')
 page('Which maps send less data after 96 attempts?','Six original meshes  ·  Ten MPI ranks  ·  Both sets of maps are screened against the original maximum rank load',815)
 txt(34,137,'Shared extracellular vertex copies',14,blue,True)
 txt(825,137,'Change in PETSc payload',14,blue,True)
 headers([285,451,595,734,947,1139,1350],['Original','Best PT-SCOTCH','New map','Change','P1','Adaptive P2','Trials within cap'],183)
 results=read('comparison_best.csv')
 for j,r in enumerate(read('restarts.csv')):
  m=r['mesh'];y=235+j*53
  txt(34,y,m.upper(),11.5,navy,True)
  for x,k in [(285,'original'),(451,'best'),(595,'new')]:num(x,y,int(r[k]),0,navy,k=='new')
  val(734,y,float(r['pct_new']))
  for x,c in [(947,'p1'),(1139,'aamf')]:
   a=next((v for v in results if v['mesh']==m and v['case']==c),None)
   if a:val(x,y,float(a['pct_all_MiB']))
   else:txt(x,y,'—',12,grey,False,'right')
  txt(1350,y,r['eligible']+' / 96',11.5,navy,False,'right')
 line(548)
 txt(34,591,'Both changes use the best eligible PT-SCOTCH map as the reference. Maps were selected before comparing PETSc bytes.',11.5,navy,True)
 txt(34,630,'We ranked candidates by shared vertex copies. The PT-SCOTCH trials reused the distributed graph and varied the random seed.',11.3,grey)
 txt(34,671,'All 96 trials count, including repeated assignments. The last column counts PT-SCOTCH trials with ten occupied ranks within the cap.',11.3,grey)
 txt(34,711,'PT-SCOTCH improved on KERMIT, GONZO and ANIMAL. These three new reference maps were tested with both solvers.',11.3,grey)
 txt(34,751,'The two methods use different search procedures and compute budgets. This comparison concerns these meshes and settings only.',11.3,grey)
 save('Restarts')
 page('RIZZO timing check with alternating run order','Four local runs per map and solver  ·  Two 10 µs steps  ·  Medians compared with the original PT-SCOTCH assignment',800)
 dat=read('medians_rizzo.csv')
 txt(34,140,'Measurement',14,blue,True);txt(485,140,'First-order EMI',14,blue,True);txt(898,140,'Adaptive P2, matrix-free',14,blue,True)
 headers([531,674,806,1050,1203,1355],['PT-SCOTCH','New map','Change']*2,182)
 for j,(k,lab,p) in enumerate([('all_MiB','PETSc payload (MiB)',1),('all_messages','Messages',0),('max_scatter_s','Scatter time (s)',3),('max_solve_s','Linear solve time (s)',3),('iterations','Iterations',0),('peak_MiB','Peak rank RSS (MiB)',1),('wall_s','Wall time (s)',3)]):
  y=234+48*j;txt(34,y,lab,11.8,navy,k in ['all_MiB','wall_s'])
  for c,x1,x2,x3 in [('p1',531,674,806),('aamf',1050,1203,1355)]:
   r=next(a for a in dat if a['case']==c and a['metric']==k)
   for x,field in [(x1,'ext'),(x2,'new')]:num(x,y,float(r[field]),p,navy,field=='new')
   if float(r['change'])==0:txt(x3,y,'0.0%',11.4,grey,True,'right')
   else:val(x3,y,float(r['change']),k in ['all_MiB','wall_s'])
 line(559)
 txt(34,603,'RIZZO sent fewer bytes in every repeat. The median wall time changed by −0.2% for P1 and −4.1% for adaptive P2.',11.7,navy,True)
 txt(34,648,'Each map ran first twice per solver. Wall time includes setup and output. Scatter and solve times use the slowest rank per event.',11.4,grey)
 txt(34,691,'The short runs show variation between blocks. The data support a reduction in communication volume. Timing remains inconclusive.',11.4,grey)
 txt(34,733,'The new map has a wider spread of element counts on RIZZO. See page 3 for the alternative with stricter load balance.',11.4,grey)
 save('Timing')
