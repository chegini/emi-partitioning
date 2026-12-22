# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import sys,json,time,subprocess,os,signal,re,hashlib,shutil,traceback
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent.parent))
import tables, measure
sys.path.insert(0,str(here.parent))
import large_guard as guard
def execute(mesh,case,mode):
 base=here.parent/mesh
 old=base/('log_'+case+'_new.json')
 ref=json.loads(old.read_text())
 name0=(base/'name').read_text().strip()
 pt=base/'best' if mesh in ('kermit','gonzo','animal') else here.parent.parent/'pt-scotch'/mesh
 d=pt if mode.startswith('pt') else (base if mode.startswith('old') else here/mesh)
 m=d/name0
 assert m.with_suffix('.part').is_file()
 root=here/mesh;name='log_'+case+'_'+mode
 dest=root/(name+'.json')
 if dest.exists():return
 cmd=ref['command'].copy()
 cmd[cmd.index('-meshname')+1]=str(m)
 cmd[cmd.index('-simID')+1]=str(root/name)
 assert cmd[cmd.index('-emi_balance_bath')+1]=='0'
 opts=ref['options'].replace(str(old.with_suffix('.csv')),str(root/(name+'.csv')))
 assert str(root/(name+'.csv')) in opts and not (root/name).exists()
 print(time.strftime('%T'),mesh,case,mode,flush=True)
 assert shutil.disk_usage('.').free>7*2**30
 start=time.monotonic();lf=root/(name+'.log')
 with lf.open('w') as log:
  proc=subprocess.Popen(cmd,cwd=root,env=dict(os.environ,PETSC_OPTIONS=opts,**ref.get("allocator",{})),stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
  try:guard.wait(proc,mesh+'_'+case)
  finally:
   if proc.poll() is None:os.killpg(proc.pid,signal.SIGTERM)
 elapsed=time.monotonic()-start
 s=lf.read_text(errors='replace')
 peaks=[int(n)/2**20 for n in re.findall(r'(\d+) +maximum resident set size',s)]
 counts=re.search(r'min/max number of local-element ranges:\s+emi_mesh:\s+min=(\d+) on rank=\d+,\s+max=(\d+)',s)
 assert proc.returncode==0 and len(peaks)==10 and counts and not re.search(r'PETSC ERROR|DIVERGED|failed to converge|did not converge',s,re.I),s[-950:]
 assert not (root/name/'petsc_err_log.txt').read_bytes().strip()
 h=re.search(r'GIT hash:\s+(\w+)',s)[1];assert h==ref['hash']
 loads=list(map(int,(d/'verified.log').read_text().split(' loads')[-1].split()))
 assert [min(loads),max(loads)]==list(map(int,counts.groups())),(counts.groups(),loads)
 v=measure.read(root,name,m.name)
 assert len(v.v)==3 and abs(v.dt-10)<1e-5 and v.v[-1].max()>-60
 key=hashlib.sha256(v.keys.tobytes()+v.mem.tobytes()).hexdigest()
 assert key==ref['surface']
 with np.load(old.with_suffix('.npz')) as orig:
  diff=float(np.abs(orig['v']-v.v).max());gap=float(np.abs(orig['gap']-v.gap).max())
 assert max(diff,gap)<1.e-3,(diff,gap)
 np.savez_compressed(root/(name+'.npz'),v=v.v.astype('f'),gap=v.gap.astype('f'))
 data=dict(allocator=ref.get("allocator",{}),mesh=mesh,case=case,mode=mode,n=ref['n'],hash=h,command=cmd,options=opts,peaks=peaks,peak=max(peaks),seconds=elapsed,counts=list(map(int,counts.groups())),surface=key,diff=diff,gap=gap)
 dest.write_text(json.dumps(data,indent=2))
 r=tables.metrics(dest)
 print('OK',r['min_tets'],r['max_tets'],round(r['all_MiB'],1),round(elapsed,2),diff,flush=True)
 for f in (root/name).iterdir():
  if f.is_file() and f.suffix in ['.pts','.elem','.igb','.lon']:f.unlink()
for arg in sys.argv[1:]:
 mesh,cases,mode=arg.split(':')
 for case in cases.split(','):execute(mesh,case,mode)
