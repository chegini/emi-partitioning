# SPDX-License-Identifier: Apache-2.0
"""Compare the one-rank pilot against verified full P2, using the LEGO analysis convention."""
import argparse,csv,json,re
from pathlib import Path
import numpy as np
from types import SimpleNamespace
def save(path,rows):
    with path.open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

def activation(v,dt):
    r=(v[:-1]<-40)&(v[1:]>=-40)
    j=np.where(r.any(axis=0))[0]
    t=np.full(v.shape[1],np.nan)
    i=r[:,j].argmax(axis=0)
    t[j]=dt*(i+(-40-v[i,j])/(v[i+1,j]-v[i,j]))
    return t

def read(root,name,mesh='both'):
    folder=root/name
    meta_path=root/(name+".json")
    meta=json.loads(meta_path.read_text()) if meta_path.exists() else {}
    if meta and 'peaks' not in meta:
        if "exit_code" in meta:
            assert meta["exit_code"]==0
        else:  # Archived assembly benchmark stores timings instead of exit codes.
            assert meta["metrics"]["case"]==name and meta["metrics"]["wall_s"]>0
            assert meta["binary_sha256"]
    with (folder/'vm.igb').open('rb') as fp:
        h=dict(re.findall(r'(\w+):(\S+)',fp.read(1024).decode('ascii')))
        assert h['type']=='float' and h['systeme']=='little_endian' and float(h.get('org_t',0))==0
        dt=float(h['inc_t'])*1000
        v=np.fromfile(fp,'<f4').reshape(int(h['t']),int(h['x']))
    assert np.isfinite(v).all() and set(v[0])=={-80.,0.}
    p=np.loadtxt(folder/(mesh+'_m.pts'),skiprows=1)
    f=np.loadtxt(folder/(mesh+'_m.elem'),skiprows=1,usecols=(1,2,3,4),dtype=int)
    xyz=p[f[:,:3]]
    # Canonical triangle key even for different local vertex numberings.
    order_xyz=np.lexsort((xyz[:,:,2],xyz[:,:,1],xyz[:,:,0]),axis=1)
    points=xyz[np.arange(len(xyz))[:,None],order_xyz]
    keys=np.column_stack([f[:,3],points.reshape(-1,9)])
    order=np.lexsort(keys.T[::-1])
    keys=keys[order]
    assert np.all(np.any(np.diff(keys,axis=0)!=0,axis=1))
    mem=v[0,order]==-80
    assert len(keys)==v.shape[1]
    sel=order[mem];x=xyz[sel]
    area=.5*np.linalg.norm(np.cross(x[:,1]-x[:,0],x[:,2]-x[:,0]),axis=1)
    assert area.min()>0
    gap=v[:,order[~mem]].astype(float)
    g=xyz[order[~mem]]
    gap_area=.5*np.linalg.norm(np.cross(g[:,1]-g[:,0],g[:,2]-g[:,0]),axis=1)
    assert gap_area.min()>0
    v=v[:,sel].astype(float)
    log=(root/(name+'.log')).read_text()
    assert len((folder/'par_stats.dat').read_text().splitlines())==len(v)+2
    return SimpleNamespace(v=v,gap=gap,gap_area=gap_area,dt=dt,t=activation(v,dt),keys=keys,mem=mem,area=area,log=log,seconds=meta.get('seconds',meta.get('wall_s')))
def norm(v,a):
    return float(np.sqrt(np.einsum('ij,ij,j->',v,v,a)))
def compare(coarse,ref):
    assert np.array_equal(coarse.keys,ref.keys) and np.array_equal(coarse.mem,ref.mem)
    step=round(coarse.dt/ref.dt)
    assert step>=1 and abs(step*ref.dt-coarse.dt)<1.e-9
    r=ref.v[::step];assert coarse.v.shape==r.shape
    d=coarse.v-r
    both=np.isfinite(coarse.t)&np.isfinite(ref.t)
    return dict(voltage_pct=100*norm(d,ref.area)/norm(r,ref.area),
                max_mV=float(abs(d).max()),shift_us=float(abs(coarse.t[both]-ref.t[both]).max()) if both.any() else '',
                disagree=int(np.count_nonzero(np.isfinite(coarse.t)!=np.isfinite(ref.t))))
