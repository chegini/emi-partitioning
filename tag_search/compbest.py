# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import numpy as np,sys,json,csv,hashlib,statistics
sys.path.insert(0,str(Path.cwd().parent))
import tables
M='rizzo robin kermit gonzo animal rmtest'.split()
def write(path,rows):
 if rows:
  with open(path+'.csv','w') as f:
   a=csv.DictWriter(f,fieldnames=rows[0]);a.writeheader();a.writerows(rows)
def pct(x,y):return 100*(x/y-1)
def parse(p):return list(map(int,p.read_text().split()))
def halo():
 times=list(csv.DictReader(open('halo.csv')))
 data=[];cand=[];trials=[]
 for m in M:
  d=Path(m);rows=(d/'graph').read_text().splitlines();n,t,k=map(int,rows[0].split())
  w,ext=map(list,zip(*(map(int,row.split()) for row in rows[1:n+1])))
  edges=[list(map(int,row.split())) for row in rows[n+1:]]
  assert len(edges)==k
  def measure(p):
   assert len(p)==n and set(p)<=set(range(10))
   loads=np.bincount(p,weights=w,minlength=10).astype(int)
   val=sum(e[1]*(len({p[j] for j in e[2:]})-1) for e in edges)
   return dict(minimum=int(loads.min()),maximum=int(loads.max()),excess=pct(loads.max(),t/10),cv=100*loads.std()/loads.mean(),copies=val,KiB=val/128)
  a=measure(ext);b=measure(parse(d/'new'));c=measure(parse(Path('matched')/m))
  assert b['maximum']<=a['maximum'] and c['maximum']<=min(1.05*t/10,a['maximum']) and c['minimum']>=a['minimum'] and c['cv']<=a['cv']
  for name,z in [('ext',a),('new',b),('matched',c)]:
   if name!='matched':
    v=[float(r[name]) for r in times if r['mesh']==m]
    assert len(v)==40 and min(v)>0
    z.update(us=statistics.median(v),p25=np.quantile(v,.25),p75=np.quantile(v,.75))
    raw=parse(d/('halo_'+name+'.txt'));assert sum(raw)==z['copies']
    z['pairs']=sum(i>0 for i in raw)
   cand.append(dict(mesh=m,mode=name,**z))
  data.append(dict(mesh=m,ext=a['KiB'],new=b['KiB'],matched=c['KiB'],change=pct(b['KiB'],a['KiB']),balanced_change=pct(c['KiB'],a['KiB']),old_load=a['excess'],new_load=b['excess'],matched_load=c['excess'],old_us=a['us'],new_us=b['us'],time_change=pct(b['us'],a['us'])))
  if m=='rizzo':cand.append(dict(mesh=m,mode='tight',**measure(parse(d/'tight'))))
 write('geometry',cand);write('exchange',data)
 for x in data:print(x['mesh'],*[round(x[a],2) for a in ('change','balanced_change','time_change')])
def compare():
 results=[]
 for m in M:
  d=Path(m)
  for c in ('p1','aamf'):
   src=Path('../pt-scotch')/m/('log_'+c+'_ext.json')
   if m in ('animal','rmtest') and c=='aamf':src=d/'log_aamf_ext.json'
   trial=int(next(r['best_trial'] for r in csv.DictReader(open('restarts.csv')) if r['mesh']==m))
   if trial:src=d/('log_'+c+'_best.json')
   if not src.exists():continue
   for mode in ('new',):
    path=d/('log_'+c+'_'+mode+'.json')
    if not path.exists() or not src.exists():continue
    a,b=map(tables.metrics,(src,path))
    for k in ('surface','sha','tetrahedra','mesh','case','membrane_faces'):assert a[k]==b[k]
    def args(p):
     j=json.loads(p.read_text());cmd=j['command']
     for key in ('-meshname','-simID'):cmd[cmd.index(key)+1]='PLACE'
     return cmd,j['options'].split(':')[0],j['options'].split(':')[-1]
    assert args(src)==args(path)
    with np.load(src.with_suffix('.npz')) as va,np.load(path.with_suffix('.npz')) as vb:
     diff,gap=[np.max(np.abs(va[k]-vb[k])) for k in ('v','gap')]
    for path0,item in ((src,a),(path,b)):
     with open(path0.with_suffix('.csv')) as f:
      rows=[float(x['Message Length'])/2**20 for x in csv.DictReader(f) if x['Stage Name']=='Main Stage' and x['Event Name']=='summary']
      assert len(rows)==10
      item['max_rank_MiB']=max(rows)
    r=dict(mesh=m,case=c,mode=mode,trial=trial,diff_mV=diff,gap_mV=gap,ext_membrane_cuts=a['cut_before'],membrane_cuts=b['cut_before'])
    for k in ['all_MiB','solve_MiB','all_messages','peak_MiB','wall_s','max_solve_s','max_scatter_s','iterations','max_tets','min_tets','max_rank_MiB']:
     r['ext_'+k]=a[k];r[k]=b[k];r['pct_'+k]=pct(b[k],a[k])
    results.append(r)
    print(m,c,mode,*[round(r['pct_'+k],1) for k in ('all_MiB','solve_MiB','all_messages','peak_MiB','wall_s','max_scatter_s')],diff,gap,a['cut_before'],b['cut_before'])
 write('comparison_best',results)
if __name__=='__main__':
 if 'solve' not in sys.argv:halo()
 compare()
