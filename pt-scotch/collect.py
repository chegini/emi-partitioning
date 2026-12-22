# SPDX-License-Identifier: Apache-2.0
import os,sys,zipfile,hashlib
from pathlib import Path
sys.path.insert(0,str(Path('..').resolve()))
import tables as study
import numpy as np, csv,json
meshes='pepe rizzo robin kermit gonzo animal rmtest'.split()
def save(f,rows):
 if not rows:return
 with open(f,'w',newline='') as fp:
  w=csv.DictWriter(fp,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def read(f):
 with open(f) as fp:return list(csv.DictReader(fp))
maps=[];halo=[];runs=[];deltas=[]
blocks=read('halo3.csv') if Path('halo3.csv').is_file() else []
for mesh in meshes:
 for suffix in ['','_H10']:
  d=Path(mesh+suffix)
  if not (d/'verified.log').exists():continue
  p=d/((d/'name').read_text()+'.part')
  state='quality'
  if (d/'seed').is_file():state='quality seed '+(d/'seed').read_text().strip()
  if (d/'repair.txt').is_file():state='rank-complete control'
  w=read(d/'weights.csv')
  loads=[sum(int(r['tets']) for r in w if int(r['rank'])==k) for k in range(10)]
  assert min(loads)>0 and loads==list(map(int,(d/'verified.log').read_text().split(' loads')[-1].split()))
  maps.append(dict(mesh=d.name,file=str(p),method=state,tags=len(w),tets=sum(loads),min_load=min(loads),max_load=max(loads),max_above_mean_pct=100*(max(loads)/np.mean(loads)-1),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
  if suffix:continue
  h=dict(mesh=mesh)
  for kind in ['tag','morton','external']:
   a=np.loadtxt((d if kind=='external' else Path('..')/d)/('halo_'+kind+'.txt'),dtype='i')
   assert a.shape==(10,10)
   h[kind+'_KiB']=a.sum()/128
   h[kind+'_messages']=int((a>0).sum())
   if blocks:
    b=[float(i[kind+'_us']) for i in blocks if i['mesh']==mesh]
    assert len(b)==12
    h[kind+'_us']=np.median(b);h[kind+'_p25'],h[kind+'_p75']=np.quantile(b,[.25,.75])
  h['change_vs_Morton_pct']=100*(h['external_KiB']/h['morton_KiB']-1)
  halo.append(h)
 for case in ('p1','aamf','cmf','aa','full','fullmf','c'):
  ext=Path(mesh)/('log_'+case+'_ext.json')
  if not ext.is_file():continue
  data=json.loads(ext.read_text())
  e=study.metrics(ext)
  for mode in ('tag','bal','ext'):
   path=ext if mode=='ext' else Path('..')/mesh/('log_'+case+'_'+mode+'.json')
   if mesh=='rmtest' and mode=='bal' and not path.exists():path=Path(mesh)/path.name # retry_morton
   if not path.exists():continue
   r=study.metrics(path)
   assert r['surface']==e['surface'] and r['sha']==e['sha'] and r['tetrahedra']==e['tetrahedra']
   runs.append(r)
   if mode=='ext':continue
   item=dict(mesh=mesh,case=case,baseline=mode,max_membrane_mV_vs_tag=data['diff'],max_disc_mV_vs_tag=data['gap'])
   for k in ['all_MiB','solve_MiB','all_messages','peak_MiB','max_scatter_s','wall_s','iterations','max_tets']:
    item['ref_'+k]=r[k];item['external_'+k]=e[k]
    item['pct_'+k]=100*(e[k]/r[k]-1)
   print(mesh,case,mode,*[round(item['pct_'+k],1) for k in ('all_MiB','peak_MiB','max_scatter_s','wall_s')])
   deltas.append(item)
save('maps.csv',maps);save('halo.csv',halo);save('solves.csv',runs);save('compare.csv',deltas)
if maps:
 with zipfile.ZipFile('EMI_partitions_10r.zip','w',zipfile.ZIP_DEFLATED) as z:
  for m in maps:z.write(m['file'])
  z.write('maps.csv')
  if Path('README.md').exists():z.write('README.md')
 with zipfile.ZipFile('EMI_partitions_10r.zip') as z:assert z.testzip() is None
