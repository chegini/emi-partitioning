# SPDX-License-Identifier: Apache-2.0
"""Summarize matched ten-rank experiments with three frozen partitions."""
import argparse
import hashlib
from pathlib import Path
import shutil
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'profile'))
from search import CASES, MODES, DATA, geometry, profile, read, write
from summarize import diff, metrics

VERSIONS = ('ptscotch','profiled','wait')
PAIRS = (('wait','profiled'), ('wait','ptscotch'), ('profiled','ptscotch'))
OUTCOMES = ('mean_wait_s','peak_wait_s','peak_solve_s','wait_fraction','wait_per_iter_s',
            'payload_MiB','messages','iterations','peak_work_s','mean_total_wait_s')


def audit(root, mesh):
    name = (DATA/mesh/'name').read_text().strip()+'.part'
    paths = (HERE.parents[1]/'paired/ptscotch'/name, HERE.parent/'profile/results/profiled'/name,
             root/'maps/wait'/name)
    rows = []
    for line in (root/'maps/logs'/(mesh+'.txt')).read_text().splitlines():
        if line.startswith(('stage=', 'spread=')):
            fields = dict(x.split('=') for x in line.split())
            if line.startswith('stage='):
                rows.append(dict(mesh=mesh, **fields))
            else:
                rows[-1].update(fields)
    a,b = rows
    for key in ('peak_tets','peak_bytes','peak_sides','peak_shared_v','peak_shared_e','halo','edge_halo'):
        if 100*int(b[key]) > 101*int(a[key]):
            raise ValueError(f'{mesh}: budget exceeded for {key}')
    if (float(b['score'])>float(a['score']) or int(b['pairs'])>int(a['pairs'])
            or int(b['membrane_cut'])>int(a['membrane_cut']) or int(b['splits'])):
        raise ValueError(f'{mesh}: invalid refinement')
    hashes = {}
    for i,(v,path) in enumerate(zip(VERSIONS,paths)):
        g = geometry(mesh,path)
        if i and any(g[k]!=int(rows[i-1][key]) for k,key in
                     [('halo','halo'),('max_tets','peak_tets'),('max_sides','peak_sides')]):
            raise ValueError(f'{mesh}: wrong geometry for {v}')
        hashes[v] = hashlib.sha256(path.read_bytes()).hexdigest()
    return rows,hashes


def validate(rows,mesh,mode,trial):
    if (len(rows)!=3 or {r['version'] for r in rows}!=set(VERSIONS)
            or len({r['active_max'] for r in rows})!=1):
        raise ValueError(f'wrong triplet {mesh} {mode} {trial}')
    start=(trial-1+CASES.index(mesh)+MODES.index(mode))%3
    for i,r in enumerate(rows):
        if (r['mesh']!=mesh or r['case']!=mode or r['version']!=VERSIONS[(start+i)%3]
                or int(r['order'])!=i+1 or int(r['repeat'])!=trial or r['steps']!='2'
                or r['voltage_ok']!='True' or not r['revision'] or int(r['iterations'])<=0):
            raise ValueError(f'inconsistent launch {r}')
        for k in ('max_vm_diff_mV','max_disc_diff_mV','previous_vm_mV','previous_disc_mV'):
            if not 0 <= float(r[k]) < .001:
                raise ValueError(f'failed {k} {mesh} {mode}')


def summarize(rows,keys):
    return {k:median(r[k] for r in rows) for k in keys}


def study(root,meshes):
    runs, ranks, structure, deltas, changes, timers = [], [], [], [], [], []
    for mesh in meshes:
        search,hashes=audit(root,mesh)
        structure.extend(search)
        count=3 if mesh in CASES[:3] else 1
        for mode in MODES:
            for t in range(1,count+1):
                stem=f'{mesh}-{mode}-{t}'
                triplet=read(root/(stem+'.csv'))
                validate(triplet,mesh,mode,t)
                by_map={}
                for row in triplet:
                    v=row['version']
                    meta=dict(mesh=mesh,case=mode,trial=t,version=v)
                    folder=root/stem/mesh/mode/v
                    observations=profile(folder)
                    result=metrics(observations)
                    result['wait_per_iter_s']=result['mean_wait_s']/int(row['iterations'])
                    ranks.extend(dict(**meta,**r) for r in observations)
                    timers.extend(dict(**meta,**r) for r in read(folder/'events.csv'))
                    item=dict(**row,**result,part_sha256=hashes[v])
                    runs.append(item)
                    by_map[v]=item
                for candidate,base in PAIRS:
                    delta={k:diff(float(by_map[base][k]),float(by_map[candidate][k])) for k in OUTCOMES}
                    deltas.append(dict(mesh=mesh,case=mode,trial=t,version=candidate,base=base,**delta))
            for v,base in PAIRS:
                sample=[d for d in deltas if (d['mesh'],d['case'],d['version'],d['base'])==(mesh,mode,v,base)]
                w=[d['mean_wait_s'] for d in sample]
                changes.append(dict(mesh=mesh,case=mode,version=v,base=base,trials=count,
                                    **summarize(sample,OUTCOMES),wait_min=min(w),wait_max=max(w),
                                    wait_wins=sum(x<0 for x in w)))
    if len({r['revision'] for r in runs})!=1:
        raise ValueError('inconsistent solver revisions')
    overall=[]
    for v,base in PAIRS:
        for mode in (*MODES,'all'):
            rows=[r for r in changes if r['version']==v and r['base']==base
                  and (mode=='all' or mode==r['case'])]
            overall.append(dict(version=v,base=base,case=mode,cases=len(rows),
                                **summarize(rows,OUTCOMES),wait_wins=sum(r['mean_wait_s']<0 for r in rows)))
    return dict(medians=overall,comparison=changes,changes=deltas,runs=runs,ranks=ranks,
                events=timers,structure=structure)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--meshes',choices=CASES,nargs='+',default=CASES)
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    tables=study(args.folder,args.meshes)
    for r in tables['medians']:
        print(r['version'],r['base'],r['case'],*(f"{k} {r[k]:+.2f}%" for k in
            ('mean_wait_s','peak_wait_s','peak_solve_s','payload_MiB')), 'wins',r['wait_wins'])
    if args.out:
        args.out.mkdir(parents=True)
        for key,table in tables.items():
            write(args.out/(key+'.csv'),table)
        shutil.copytree(args.folder/'maps',args.out/'maps')
