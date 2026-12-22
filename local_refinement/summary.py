# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import numpy as np,sys,json,csv,hashlib
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import tables
meshes='pepe rizzo robin kermit gonzo animal rmtest'.split()
methods='tag morton tol near opt ext hybrid'.split()
def read(path):
 with open(path) as f:return list(csv.DictReader(f))
def save(name,rows):
 with open(name,'w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
timings=read('halo.csv') if Path('halo.csv').exists() else []
def delta(a,b):return 100*(a/b-1)
def compute():
 results=[];pairs=[];geo=[];impact=[]
 for m in meshes:
  d=Path(m)
  raw={x[1]:list(map(int,x[2:])) for x in [l.split() for l in (d/'results.log').read_text().splitlines() if l.startswith('RESULT')]}
  edges={x[0]:list(map(int,x[1:])) for x in [l.split() for l in (d/'edges.txt').read_text().splitlines()]}
  ref=next(r for r in read('../geometry.csv') if r['mesh']==m)
  assert raw['morton'][4]==int(float(ref['bal_extra_vertex_copies']))
  assert raw['tag'][4]==int(float(ref['tag_extra_vertex_copies']))
  variants={}
  for k in methods:
   path=d/(k+'.bin')
   mask=np.fromfile(path,dtype='u1')
   load=np.bincount(mask,minlength=10)
   assert mask.size==int(float(ref['tets'])) and load.size==10 and min(load)>0
   if k in ['morton','tol','opt','near','hybrid']:assert max(load)<=mask.size*1.05/10
   matrix=np.loadtxt(d/('halo_'+k+'.txt'),dtype=int)
   if k!='opt':
    n,lo,hi,faces,vertices,changed=raw[k]
    assert (lo,hi,vertices)==(min(load),max(load),matrix.sum())
   if k in edges:assert matrix.sum()==edges[k][0]
   if k=='ext':assert np.array_equal(matrix,np.loadtxt(Path('../pt-scotch')/m/'halo_external.txt',dtype=int))
   if k=='hybrid' and m not in ('pepe','rizzo'):assert path.read_bytes()==(d/'ext.bin').read_bytes()
   if k=='opt':
    source=(d/'optimizer.log').read_text().split()[1]
   else:source='ext' if k=='hybrid' else 'tag' if k not in ['tag','ext'] else ''
   units=[float(i[k]) for i in timings if i['mesh']==m]
   if timings:assert len(units)==14 and min(units)>0
   a=dict(mesh=m,mode=k,starting_map=source,tetrahedra=mask.size,min_tets=min(load),max_tets=max(load),excess_pct=delta(max(load),mask.size/10),vertex_copies=matrix.sum(),edge_copies=edges[k][1] if k in edges else '',KiB=matrix.sum()/128,pairs=int(np.count_nonzero(matrix)),us=np.median(units) if units else '',p25=np.quantile(units,.25) if units else '',p75=np.quantile(units,.75) if units else '',sha256=hashlib.sha256(mask).hexdigest())
   geo.append(a);variants[k]=a
  r=variants['morton'];y=variants['opt']
  p=dict(mesh=m,initial=y['starting_map'],over_pct=y['excess_pct'],edge_change_pct=delta(y['edge_copies'],r['edge_copies']))
  for k in methods:p[k+'_KiB']=variants[k]['KiB'];p[k+'_change_pct']=delta(variants[k]['KiB'],r['KiB'])
  p.update(morton_us=r['us'],opt_us=y['us'],time_change_pct=delta(y['us'],r['us']) if timings else '')
  impact.append(p)
  for c in ('p1','aamf'):
   runs={}
   for k in methods:
    path=d/('log_'+c+'_'+k+'.json')
    if not path.exists():continue
    a=tables.metrics(path);j=json.loads(path.read_text())
    assert a['mode']==k and (a['min_tets'],a['max_tets'])==(variants[k]['min_tets'],variants[k]['max_tets'])
    assert a['sha'].startswith('f5055d9db') and j['owner']==k+'.bin'
    a.update(diff_mV=j['diff'],gap_mV=j['gap'])
    runs[k]=a;results.append(a)
   if 'morton' not in runs:continue
   b=runs['morton']
   for k,a in runs.items():
    if k=='morton':continue
    assert b['surface']==a['surface']
    z=dict(mesh=m,case=c,mode=k)
    for field in ('all_MiB','solve_MiB','all_messages','peak_MiB','wall_s','max_solve_s','max_scatter_s','iterations','max_tets'):
     z['baseline_'+field]=b[field];z[field]=a[field];z['pct_'+field]=delta(a[field],b[field])
    pairs.append(z)
 save('geometry.csv',geo);save('effect.csv',impact);save('solves.csv',results);save('comparison.csv',pairs)
 print('Geometry: tolerance, near, opt, edge counts and halo timing vs Morton')
 for p in impact:print(p['mesh'],p['initial'],*[round(p[k],2) if p[k]!='' else None for k in ('tol_change_pct','near_change_pct','opt_change_pct','edge_change_pct','time_change_pct')])
 print('Solver cases',len(results),'max diffs',max(r['diff_mV'] for r in results),max(r['gap_mV'] for r in results))
 for z in pairs:
  print(z['mesh'],z['case'],z['mode'],*[round(z['pct_'+k],1) for k in ['all_MiB','solve_MiB','peak_MiB','wall_s']])
if __name__=='__main__':compute()
