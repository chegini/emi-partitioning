# SPDX-License-Identifier: Apache-2.0
"""Calibrate rank-local memory and time-dependent edge counts on archived runs."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'auto'))
from report import CASES, MODES, ORDER, part, geometry, read, write, SEEDS, loads
from choose import MPI

ARCHIVE = HERE.parent/'auto/results'
BASES = dict(ptscotch=SEEDS['ptscotch'], static=ARCHIVE/'maps/static', front=ARCHIVE/'maps/front')
FEATURES = ('nnz','sides','shared_v','tets')


def geometry_rows(path):
    rows = [dict(x.split('=') for x in line.split()) for line in path.read_text().splitlines()
            if line.startswith('rank=')]
    if [int(r['rank']) for r in rows] != list(range(10))*2:
        raise ValueError(f'bad geometry log {path}')
    return np.array([[float(r[key]) for key in FEATURES] for r in rows[-10:]])


def fit(x, y, prior):
    # Standardized ridge with nonnegative slopes and a weak structural prior.
    # Enumerating active sets is exact and cheap for four to six variables.
    sx = np.maximum(x.std(axis=0), 1.)
    z = (x-x.mean(axis=0))/sx
    target = y-y.mean()
    w0 = np.asarray(prior)*sx
    lam = .25*len(y)
    best = float('inf')
    for mask in range(1 << len(prior)):
        use = [j for j in range(len(prior)) if mask & (1 << j)]
        a = z[:,use]
        w = np.zeros(len(prior))
        if use:
            w[use] = np.linalg.solve(a.T@a + lam*np.eye(len(use)), a.T@target + lam*w0[use])
        if min(w) < 0:
            continue
        error = np.sum((z@w-target)**2)+lam*np.sum((w-w0)**2)
        if error < best:
            best, coef = error, w/sx
    residual = (y-x@coef).reshape(-1,10)
    # Shrink rank effects to avoid fitting a single memory measurement.
    bias = .5*residual.mean()+.5*residual.mean(axis=0)
    return coef, bias


def train(mesh, controls):
    raw = read(ARCHIVE/'ranks.csv')
    runs = read(ARCHIVE/'runs.csv')
    features, observations, rising = [], [], []
    visited = set()
    for v in ORDER:
        path = part(mesh,BASES[v])
        digest = sha256(path.read_bytes()).hexdigest()
        records = [r for r in runs if r['mesh']==mesh and r['version']==v]
        if not records or any(r['part_sha256']!=digest or r['voltage_ok']!='True'
                              or r['steps']!='2' for r in records):
            raise ValueError('stale or invalid rank calibration')
        if digest in visited:
            continue
        visited.add(digest)
        log = controls/(mesh+'.log') if v=='ptscotch' else ARCHIVE/'maps/search'/mesh/(v+'.log')
        geom = geometry_rows(log)
        if max(geom[:,3]) != geometry(mesh,path)['max_tets']:
            raise ValueError('partition and geometry disagree')
        features.append(geom)
        rising.extend(loads(ARCHIVE/'pilot'/(mesh+'.csv'),path))
        obs = []
        for mode in MODES:
            trials = []
            for run in records:
                if run['case']!=mode:
                    continue
                rows = [r for r in raw if (r['mesh'],r['version'],r['case'],r['trial']) ==
                        (mesh,v,mode,run['repeat'])]
                if [int(r['rank']) for r in rows]!=list(range(10)):
                    raise ValueError('incomplete rank observations')
                trials.append([[float(r[k]) for k in ('extra','peak_MiB','edges_1','edges_2')]
                               for r in rows])
            obs.append(np.median(trials,axis=0))
        observations.append(obs)
    x = np.concatenate(features)
    h = np.array(rising,dtype=float)
    y = np.concatenate(observations,axis=1)
    # Least squares through zero for each time slice. No edges are assigned
    # to ranks with zero pilot hits in this approximation.
    scale = (h*y[1,:,2:]).sum(axis=0)/np.maximum(1,(h*h).sum(axis=0))
    active = (h*scale).max(axis=1)
    model = [scale]
    for j in range(2):
        extra,rss = y[j,:,:2].T
        a,b = fit(x,extra,[extra.mean()/x[:,0].mean(),0,0,0])
        inputs = np.column_stack((x,extra,active*j))
        # Prior slopes in MiB per unit. Allow a larger per-edge term for P2.
        c,d = fit(inputs,rss,np.array([32,256,256,96,24,256*j])/2**20)
        model.extend((a,c,b,d))
    return model


def save(path, model):
    with path.open('x') as out:
        print('RSS1 10 2',file=out)
        for row in model:
            print(*[format(x,'.17g') for x in row],file=out)


def generate(mesh,base,out):
    log = out/'search'/mesh
    log.mkdir(parents=True)
    target = part(mesh,out/'maps/memory')
    target.parent.mkdir(parents=True,exist_ok=True)
    pilot = ARCHIVE/'maps/search'/mesh/'front.txt'
    save(log/'model.txt',train(mesh,out/'controls'))
    source = part(mesh,BASES['front'])
    start = time.monotonic()
    with (log/'refine.log').open('x') as stream:
        subprocess.run([os.environ.get('MPIEXEC','mpiexec'),'-n','10',MPI/'emi-fem',
                        '--memory',log/'model.txt','--front',pilot,base/mesh/target.stem,
                        '10','48',source,target],stdout=stream,check=True)
    elapsed = time.monotonic()-start
    geometry(mesh,target)
    print(mesh,round(elapsed,2),source.read_bytes()!=target.read_bytes(),flush=True)
    return dict(mesh=mesh,seconds=elapsed,source=sha256(source.read_bytes()).hexdigest(),
                target=sha256(target.read_bytes()).hexdigest())


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('output',type=Path)
    args = p.parse_args()
    write(args.output/'generation.csv',[generate(m,args.base,args.output) for m in CASES])
