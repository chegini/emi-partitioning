# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import time,os,json,re,sys,subprocess,shutil,signal,tempfile,hashlib
import numpy as np
from measure import read
here=Path(__file__).resolve().parent
src=Path.home()/'test/simula_EMI_2026'
meshes={p.parent.parent.name[2:]:p.with_suffix('') for p in src.glob('[2-6]*/meshes/*.elem')}
meshes['pepe']=here.parent/'PEPE-review.YXMvzv/pepe_sep_domi'
meshes['rmtest']=Path.home()/'test/bugreport/input/rmtest-6x5x4-fini'
build=here.parent/'emi-split-20261220'
def run(mesh,case,mode):
    root=here/mesh
    root.mkdir(exist_ok=True)
    name=case+'_'+mode
    if os.getenv('PROFILE'):name='log_'+name
    fn=root/(name+'.json')
    if fn.exists():return
    coarse=case.startswith('c')
    base=mode=='base'
    mf=case.endswith('mf')
    aa=case.startswith(('aa','c'))
    p2=case!='p1'
    assert mesh in meshes and mode in ['base','tag','bal'] and case in ['p1','full','fullmf','aa','aamf','c','cmf']
    m=meshes[mesh] if not coarse else (here.parent/({'rizzo':'RIZZO.F5n0dS','robin':'ROBIN.l3qDEz'}[mesh]) if mesh in ('rizzo','robin') else root)/'meshes/H10'
    if mesh=='pepe' and coarse:m=meshes['pepe'].parent/'H10'
    assert m.with_suffix('.elem').is_file(),m
    exe=build/('memory-review/reference' if base else 'field')/'_build/bin/openCARP'
    opts=('-emip2_aa_matrix_free true' if aa else '-emip2_matrix_free true') if mf else ''
    if os.getenv('PROFILE'):opts+=' -log_view ascii:'+str(root/(name+'.csv'))+':ascii_csv'
    cmd=['mpiexec','-n','10','/usr/bin/time','-l',str(exe),'+F',str(here/'screen.par'),'-meshname',str(m),'-simID',str(root/name),'-flavor','petsc','-phys_region[0].ptype',str(7 if p2 else 6),'-p2_parab_pc',str(int(p2)),'-emip2_aa',str(int(aa))]
    if mesh=='pepe':cmd+=['-stim[0].elec.geomID','107']
    if mesh=='rmtest':cmd+=['-stim[0].elec.geomID','139']
    if not base:cmd+=['-emi_balance_bath',str(int(mode=='bal'))]
    print(time.strftime('%T'),mesh,name,flush=True)
    lf=root/(name+'.log')
    assert not (root/name).exists()
    assert shutil.disk_usage('.').free>3*2**30
    start=time.monotonic()
    with lf.open('w') as log:
        proc=subprocess.Popen(cmd,cwd=root,env=dict(os.environ,PETSC_OPTIONS=opts),stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        try:
            from guard import wait;wait(proc,name)
        finally:
            if proc.poll() is None:os.killpg(proc.pid,signal.SIGTERM)
    sec=time.monotonic()-start
    s=lf.read_text(errors='replace')
    peaks=[int(n)/2**20 for n in re.findall(r'(\d+) +maximum resident set size',s)]
    counts=re.search(r'min/max number of local-element ranges:\s+emi_mesh:\s+min=(\d+) on rank=\d+,\s+max=(\d+)',s)
    h=re.search(r'GIT hash:\s+(\w+)',s)[1]
    assert h.startswith('1af770b6c' if base else 'f5055d9db'),h
    assert proc.returncode==0 and len(peaks)==10 and counts and not re.search(r'PETSC ERROR|DIVERGED|failed to converge|did not converge',s,re.I),s[-950:]
    assert not (root/name/'petsc_err_log.txt').read_bytes().strip()
    v=read(root,name,m.name)
    assert len(v.v)==3 and abs(v.dt-10)<1e-5 and v.v[-1].max()>-60
    key=hashlib.sha256(v.keys.tobytes()+v.mem.tobytes()).hexdigest()
    np.savez_compressed(root/(name+'.npz'),v=v.v.astype('f'),gap=v.gap.astype('f'))
    with m.with_suffix('.elem').open() as f:n=int(f.readline())
    data=dict(mesh=mesh,case=case,mode=mode,n=n,hash=h,command=cmd,options=opts,peaks=peaks,peak=max(peaks),seconds=sec,counts=list(map(int,counts.groups())),surface=key)
    fn.write_text(json.dumps(data,indent=2))
    print('OK',data['counts'],max(peaks),round(sec,2),flush=True)
    for f in (root/name).iterdir():
        if f.is_file() and f.suffix in ['.pts','.elem','.igb','.lon']:f.unlink()
if __name__=='__main__':
    for job in sys.argv[1:]:
        meshes0,cases,modes=job.split(':')
        for mesh in meshes0.split(','):
            for case in cases.split(','):
                for mode in modes.split(','):run(mesh,case,mode)
