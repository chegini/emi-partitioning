# SPDX-License-Identifier: Apache-2.0
"""Pair only identical 10-rank experiments. Run from load_v2."""
from pathlib import Path
import numpy as np
import sys,csv,statistics,re,json,os
sys.path.insert(0,str(Path.cwd().parent.parent))
import tables
M='rizzo robin kermit gonzo animal rmtest'.split()
def read(p):
 with open(p) as f:return list(csv.DictReader(f))
def write(path,rows):
 with open(path,'w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def meta(p):
 d=json.loads(p.read_text()); cmd=d['command'].copy()
 assert cmd[cmd.index('-n')+1]=='10' and len(d['peaks'])==10 and max(d['peaks'])==d['peak']
 for k in ['-meshname','-simID']:cmd[cmd.index(k)+1]='_'
 log=p.with_suffix('.log').read_text()
 assert not re.search('PETSC ERROR|DIVERGED|failed to converge|did not converge',log,re.I)
 assert len(re.findall('maximum resident set size',log))==10
 assert sorted(int(r['Rank']) for r in read(p.with_suffix('.csv')) if r['Stage Name']=='Main Stage' and r['Event Name']=='summary')==list(range(10))
 return (cmd,d['options'].split(':')[0],d['allocator'],d['hash'],d['surface'],d['n'])
def metrics(p):
 d=tables.metrics(p);s=p.with_suffix('.log').read_text()
 d['init_s']=float(re.search(r'EMI init total in ([0-9.]+)',s)[1])
 d['peak_faces']=int(re.search(r'emi_surfmesh_w_counter_face:\s+min=\d+ on rank=\d+,\s+max=(\d+)',s)[1])
 return d
keys=['peak_MiB','wall_s','all_MiB','solve_MiB','max_solve_s','max_scatter_s','all_messages','iterations','max_tets','peak_faces','init_s','footprint_MiB']
def compare(ids=('',),final=False):
 rows=[]
 for m in M:
  for c in ('p1','aamf'):
   for rep in ids:
    a,b=[Path(m)/('log_'+c+'_'+mode+rep+'.json') for mode in ('pt','v2')]
    if not (a.exists() and b.exists()):continue
    assert meta(a)==meta(b)
    aa,bb=map(metrics,(a,b))
    with np.load(a.with_suffix('.npz')) as va,np.load(b.with_suffix('.npz')) as vb:
     assert va['v'].shape[0]==vb['v'].shape[0]==3
     dv,dg=[float(np.max(np.abs(va[k]-vb[k]))) for k in ('v','gap')]
    assert max(dv,dg)<.001
    r=dict(mesh=m,case=c,rep=rep or '1',max_diff_mV=dv,max_gap_mV=dg,pt_cut=aa['cut_before'],v2_cut=bb['cut_before'],pt_active=aa['active_max'],v2_active=bb['active_max'])
    for k in keys:
     r['pt_'+k]=aa[k];r['v2_'+k]=bb[k];r['pct_'+k]=100*(bb[k]/aa[k]-1)
    rows.append(r)
    print(m,c,rep,*(round(r['pct_'+k],2) for k in keys[:6]),r['pt_cut'],r['v2_cut'],flush=True)
 if rows:
  for k in keys[:6]:print(k,round(statistics.median(r['pct_'+k] for r in rows),3),sum(r['pct_'+k]<0 for r in rows),'/',len(rows))
 if final:
  assert len(rows)==12
  write('paired_results.csv',rows)
 return rows
if __name__=='__main__':compare(final='final' in sys.argv)
