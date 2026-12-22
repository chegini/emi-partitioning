# SPDX-License-Identifier: Apache-2.0
"""Cross-check the measured maps against their tag assignments and PETSc logs."""
from pathlib import Path
from compare import M,read,write,meta
import re, json, statistics, math
def integers(path):return list(map(int,path.read_text().split()))
def run(final):
 out=[]
 for m in M:
  graph=Path('..')/m
  ref=next(r for r in read('../restarts.csv') if r['mesh']==m)
  assignments={'v2':integers(Path(m+'.assignment')),'pt':list(map(int,(graph/'trials').read_text().splitlines()[int(ref['best_trial'])].split()))}
  key={int(x):int(y) for x,y in (r.split() for r in (graph/'tags').read_text().splitlines())}
  for case in ('p1','aamf'):
   for name,part in assignments.items():
    p=Path(m)/('log_'+case+'_'+name+'.json')
    if not p.exists():
     if final:raise ValueError(p)
     continue
    meta(p)
    j=json.loads(p.read_text())
    cmd=j['command']
    mesh=Path(cmd[cmd.index('-meshname')+1])
    raw=integers(mesh.with_suffix('.part'));assert raw[0]==len(raw)-1==2*len(key)
    assert {t:part[k] for t,k in key.items()}==dict(zip(raw[1::2],raw[2::2]))
    assert set(part)==set(range(10))
    assert cmd[cmd.index('-emi_balance_bath')+1]=='0'
    assert cmd[cmd.index('-phys_region[0].ptype')+1]==('7' if case=='aamf' else '6')
    assert cmd[cmd.index('-emip2_aa')+1]==str(int(case=='aamf'))
    assert ('-emip2_aa_matrix_free true' in j['options'])==(case=='aamf')
    assert j['hash']=='f5055d9db70d98a52153c766b9de13c48bff6d43'
    assert (case=='aamf' and m=='rmtest')==bool(j['allocator'])
    log=p.with_suffix('.log').read_text()
    geom=next(r for r in read(m+'/metrics.csv') if r['map']==('PT' if name=='pt' else name))
    h=int(geom['copies'])
    assert h==sum(integers(mesh.parent/'halo_external.txt'))
    assert h==int(ref['best']) if name=='pt' else h<int(ref['best'])
    assert int(geom['peak_tets'])==max(j['counts'])
    a=re.findall(r'AA t=([0-9.]+) ms active_edges=(\d+)/(\d+)',log)
    if case=='aamf':assert [float(z[0]) for z in a]==[0,.01,.02] and int(a[1][1])>0
    peak=int(re.search(r'emi_surfmesh_w_counter_face:\s+min=\d+ on rank=\d+,\s+max=(\d+)',log)[1])
    print(m,case,name,h,peak,int(geom['peak_faces']),peak-int(geom['peak_faces']))
    out.append(dict(mesh=m,case=case,map=name,pt_trial=ref['best_trial'],halo=h,peak_observed=peak,peak_predicted=geom['peak_faces'],peak_RSS_MiB=j['peak'],elapsed_s=j['seconds']))
 if final:
  assert len(out)==24
  write('validation.csv',out)
if __name__=='__main__':
 import sys
 run('final' in sys.argv)
