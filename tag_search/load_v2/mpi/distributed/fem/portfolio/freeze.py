# SPDX-License-Identifier: Apache-2.0
"""Select a map using only prior paired trials, then lock it for a new horizon."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import median
import argparse
import sys
import math

F=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(F.parent/'paired'))
from select_maps import CASES, DATA, geometry, read, write

MODES=('p1','adaptive')
PT=F.parent/'paired/ptscotch'
SOURCES={
    'independent':F/'maps/independent', 'hybrid':F/'maps/hybrid',
    'joint':F/'joint/chosen/joint','profiled':F/'profile/results/profiled',
    'wait':F/'wait/results/maps/wait','static':F/'auto/results/maps/static',
    'front':F/'auto/results/maps/front','memory':F/'memory/results/maps/memory'}
INPUTS=('','joint','profile','wait','auto','memory')
KEYS=('payload_MiB','messages','peak_MiB','seconds','iterations')
def filename(mesh):
    return (DATA/mesh/'name').read_text().strip()+'.part'

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def candidates():
    samples=defaultdict(list)
    for study in INPUTS:
        rows=read(F/study/'results/runs.csv')
        controls={(r['mesh'],r['case'],r['repeat']):r for r in rows if r['version']=='ptscotch'}
        for row in rows:
            mesh,mode,v=row['mesh'],row['case'],row['version']
            if v=='ptscotch':
                continue
            ref=controls[mesh,mode,row['repeat']]
            name=filename(mesh)
            fp=digest(SOURCES[v]/name)
            if (row['steps'] not in ('2','10') or row.get('part_sha256',fp)!=fp or
                ref.get('part_sha256',digest(PT/name))!=digest(PT/name) or
                any(row[k]!=ref[k] for k in ('revision','active_max','steps')) or
                row.get('cg_tol_parab','1e-8')!=ref.get('cg_tol_parab','1e-8') or
                row['voltage_ok']!='True'):
                raise ValueError(f'Unmatched record {study} {mesh} {mode} {v}')
            if fp==digest(PT/name):
                continue
            ratios={k:100*(float(row[k])/float(ref[k])-1) for k in KEYS if row[k] and ref[k]}
            if not all(math.isfinite(x) for x in ratios.values()):
                raise ValueError('Nonfinite input')
            samples[mesh,mode,fp].append(dict(v=v,study=study,**ratios))
    return samples


def score(rows):
    # Avoid counting byte-identical aliases within a study as separate votes.
    values={}
    for k in KEYS:
        grouped=defaultdict(list)
        for row in rows:
            if k in row:
                grouped[row['study']].append(row[k])
        values[k]=median(median(x) for x in grouped.values()) if grouped else None
    b,m,r,t,i=(values[k] for k in KEYS)
    eligible = b<0 and m<0 and (r is None or r<=5) and t<=6
    # Positive resource regressions incur a penalty. Do not reward a noisy
    # memory or time reduction. Missing RSS pays the full 5% penalty.
    cost=.50*b+.20*m+.10*i+.10*max(0,t)+.10*(5 if r is None else max(0,r))
    return dict(**values,eligible=eligible,score=cost)


def select():
    archive=[]
    for (mesh,mode,fp),rows in sorted(candidates().items()):
        methods=sorted(set(x['v'] for x in rows))
        archive.append(dict(mesh=mesh,case=mode,method=methods[0],aliases='+'.join(methods),
                            sha256=fp,n=len(rows),**score(rows)))
    choices=[]
    for mesh in CASES:
        name=filename(mesh)
        for mode in MODES:
            options=[x for x in archive if (x['mesh'],x['case'])==(mesh,mode)
                     and x['eligible'] and x['score']<0]
            best=min(options,key=lambda x:(x['score'],x['sha256'])) if options else None
            v=best['method'] if best else 'ptscotch'
            path=(SOURCES[v] if best else PT)/name
            geometry(mesh,path)
            choices.append(dict(mesh=mesh,case=mode,method=v,sha256=digest(path),
                                control_sha256=digest(PT/name),steps=4,
                                cg_tol_parab='1e-10' if (mesh,mode)==('rmtest','p1') else '1e-8'))
    return archive,choices

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    out=p.parse_args().out
    archive,choices=select()
    out.mkdir(parents=True,exist_ok=False)
    write(out/'scores.csv',archive)
    write(out/'frozen.csv',choices)
    for r in choices:
        name=filename(r['mesh'])
        folder=out/r['case']/'selected'
        folder.mkdir(exist_ok=True,parents=True)
        (folder/name).write_bytes((SOURCES.get(r['method'],PT)/name).read_bytes())
        print(r['mesh'],r['case'],r['method'])
