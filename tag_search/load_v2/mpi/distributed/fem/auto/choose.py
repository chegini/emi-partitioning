# SPDX-License-Identifier: Apache-2.0
"""Freeze a seed using earlier runs, then refine twice with identical guards."""
import argparse
from hashlib import sha256
from pathlib import Path
import math
import os
from statistics import median, mean
import subprocess
import sys
import time

F=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(F/'profile'))
from search import CASES, MODES, MPI, DATA, geometry, read, write

SEEDS={'ptscotch':F.parent/'paired/ptscotch', 'profiled':F/'profile/results/profiled',
       'wait':F/'wait/results/maps/wait'}
TERMS={'payload_MiB':.17,'messages':.08,'peak_hierarchy':.18,'peak_fine':.07,
       'iterations':.10,'mean_wait_s':.10,'peak_solve_s':.20,'peak_work_s':.10}


def rank_seeds(mesh,name,history):
    trials=[r for r in history if r['mesh']==mesh]
    score=[]
    for version,source in SEEDS.items():
        fp=sha256((source/name).read_bytes()).hexdigest()
        solver=[]
        for case in MODES:
            subset=[r for r in trials if r['case']==case]
            control={r['repeat']:r for r in subset if r['version']=='ptscotch'}
            runs=[r for r in subset if r['version']==version]
            if (not runs or len(runs)!=len(control) or {r['repeat'] for r in runs}!=control.keys()
                or any(r['part_sha256']!=fp or r['voltage_ok']!='True'
                       or r['revision']!=control[r['repeat']]['revision'] or r['steps']!='2' for r in runs)):
                raise ValueError('incomplete or stale historical input')
            ratios={k:median(float(r[k])/float(control[r['repeat']][k]) for r in runs) for k in TERMS}
            if not all(math.isfinite(x) and x>0 for x in ratios.values()):
                raise ValueError('invalid calibration')
            # Winsorize times only: single short samples can have large outliers.
            for k in ('mean_wait_s','peak_solve_s','peak_work_s'):
                ratios[k]=min(1.15,max(.85,ratios[k]))
            solver.append(sum(ratios[k]*w for k,w in TERMS.items()))
        score.append(dict(mesh=mesh,seed=version,p1=solver[0],adaptive=solver[1],
                          score=.75*mean(solver)+.25*max(solver),sha256=fp))
    winner=min(score,key=lambda r:r['score'])
    for row in score:
        row['selected']=row is winner
    return winner['seed'],score


def prepare(mesh,path):
    source=DATA/mesh
    pairs={int(t):int(g) for t,g in (s.split() for s in (source/'tags').read_text().splitlines())}
    groups={g:t for t,g in pairs.items()}
    volumes=(source/'graph').read_text().splitlines()
    n=int(volumes[0].split()[0])
    if set(groups)!=set(range(n)):
        raise ValueError('wrong group count')
    hits=[[0,0] for _ in range(n)]
    seen=set()
    for r in read(path):
        tag=int(r['tag'])
        if tag in seen or tag not in pairs:
            raise ValueError('missing or duplicate tag')
        seen.add(tag)
        for t in range(2):
            x=int(r[f'rising_{t+1}'])
            if not 0<=x<=int(r['faces']):
                raise ValueError('bad pilot count')
            hits[pairs[tag]][t]+=x
    if not any(map(sum,hits)):
        raise ValueError('pilot did not capture depolarization')
    return [(groups[g],int(volumes[g+1].split()[0]),*hits[g]) for g in range(n)]


def generate(mesh,root,base):
    name=(DATA/mesh/'name').read_text().strip()
    part=name+'.part'
    dest=root/'maps'
    work=dest/'search'/mesh
    work.mkdir(parents=True)
    seed,scores=rank_seeds(mesh,part,read(F/'wait/results/runs.csv'))
    write(work/'selection.csv',scores)
    inputs=prepare(mesh,root/'pilot'/(mesh+'.csv'))
    for mode,n in [('static',0),('front',2)]:
        path=dest/mode/part
        path.parent.mkdir(exist_ok=True)
        weights=work/(mode+'.txt')
        weights.write_text(f'{len(inputs)} {n}\n'+''.join(
            ' '.join(map(str,row[:2+n]))+'\n' for row in inputs))
        start=time.monotonic()
        command=[os.environ.get('MPIEXEC','mpiexec'),'-n','10',MPI/'emi-fem','--front',weights,
                 base/mesh/name,'10','48',SEEDS[seed]/part,path]
        with (work/(mode+'.log')).open('x') as out:
            subprocess.run(command,stdout=out,check=True)
        seconds=time.monotonic()-start
        check=geometry(mesh,path)
        print(mesh,seed,mode,round(seconds,2),check['halo'],sha256(path.read_bytes()).hexdigest()[:12],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('meshes',choices=CASES,nargs='+')
    args=p.parse_args()
    for case in args.meshes:
        generate(case,Path.cwd(),args.base.resolve())
