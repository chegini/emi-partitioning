# SPDX-License-Identifier: Apache-2.0
"""Select a reusable ten-way map from geometric features before running any solvers."""
from pathlib import Path
import argparse
import csv
import shutil
import os
import subprocess

HERE=Path(__file__).resolve().parent
MPI=HERE.parents[1]
DATA=MPI.parent.parent
CASES=['rizzo','robin','kermit','gonzo','animal','rmtest']
def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def write(path,rows):
    with open(path,'x',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        out.writeheader()
        out.writerows(rows)

def geometry(mesh,path):
    source=DATA/mesh
    tags=dict(tuple(map(int,x.split())) for x in (source/'tags').read_text().splitlines())
    graph=(source/'graph').read_text().splitlines()
    n,total,nets=map(int,graph[0].split())
    f=[list(map(int,x.split())) for x in (MPI.parent/(mesh+'.surf')).read_text().splitlines()]
    v=list(map(int,path.read_text().split()))
    if len(v)!=2*len(tags)+1 or v[0]!=len(v)-1 or set(v[1::2])!=tags.keys() or set(v[2::2])!=set(range(10)):
        raise ValueError(f'wrong coverage in {path}')
    owners={}
    for t,r in zip(v[1::2],v[2::2]):
        if owners.setdefault(tags[t],r)!=r:
            raise ValueError('split tag group')
    loads=[[0]*3 for r in range(10)]
    for j in range(n):
        for k,w in enumerate([int(graph[j+1].split()[0])]+f[j]):
            loads[owners[j]][k]+=w
    tets,sides,inside=zip(*loads)
    if sum(tets)!=total or len(graph)!=1+n+nets:
        raise ValueError('mesh mismatch')
    halo=0
    for line in graph[n+1:]:
        num,count,*ids=map(int,line.split())
        if len(ids)!=num:
            raise ValueError('bad net')
        halo+=count*(len({owners[i] for i in ids})-1)
    # Two independent overload proxies. Include the busiest interface rank
    # because surface assembly and vector storage are concentrated there.
    peak=max(.68*v*10/total+.32*s*10/sum(sides) for v,s,_ in loads)
    return dict(mesh=mesh,halo=halo,min_tets=min(tets),max_tets=max(tets),
                max_sides=max(sides),peak_proxy=peak,
                overload=peak-1+.35*(max(tets)*10/total-1)+.15*(max(sides)*10/sum(sides)-1))

def generate(base,dest):
    dest.mkdir(parents=True)
    for mesh in CASES:
        name=(DATA/mesh/'name').read_text().strip()
        cmd=[os.environ.get('MPIEXEC','mpiexec'),'-n','10',MPI/'emi-refine',
             base/mesh/name,dest/(name+'.part'),'10','--blocks','90','--starts','16']
        run=subprocess.run(cmd,check=True,text=True,capture_output=True)
        (dest/(mesh+'.txt')).write_text(run.stdout.splitlines()[-1]+'\n')

def collect(base,folder,out):
    log=[]
    rows=[]
    refs={r['mesh']:r for r in read(DATA/'restarts.csv')}
    for mesh in CASES:
        name=(DATA/mesh/'name').read_text().strip()+'.part'
        ref=refs[mesh]
        ptpath=base/mesh if int(ref['best_trial'])==0 else base.parent/'tag_search'/mesh/'best'
        for method,path in [('revised',folder),('ptscotch',ptpath),
                            ('p1',HERE.parent/'results/p1'),('adaptive',HERE.parent/'results/adaptive')]:
            row=geometry(mesh,path/name)
            if method=='revised':
                stats=dict(x.split('=') for x in (folder/(mesh+'.txt')).read_text().split())
                if row['halo']!=int(stats['halo']) or row['max_tets']!=int(stats['max_tets']):
                    raise ValueError('generation mismatch')
                log.append(dict(mesh=mesh,**stats))
            if method=='ptscotch' and row['halo']!=int(ref['best']):
                raise ValueError('unexpected PT-SCOTCH map')
            rows.append(dict(**row,method=method))
            if method in ('revised','ptscotch'):
                (out/method).mkdir(parents=True,exist_ok=True)
                target=out/method/name
                if target.exists():
                    raise FileExistsError(target)
                shutil.copyfile(path/name,target)
    write(out/'generation.csv',log)
    write(out/'geometry.csv',rows)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('dest',type=Path)
    a=p.parse_args()
    generate(a.base,a.dest/'generated')
    collect(a.base,a.dest/'generated',a.dest)
