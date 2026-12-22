# SPDX-License-Identifier: Apache-2.0
"""Project pilot costs onto intact EMI tags and freeze the lowest-scoring map."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import math

F = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(F.parent / 'paired'))
from select_maps import CASES, DATA, MPI, geometry, read, write

MODES = ('p1','adaptive')
TAGS = ('fine','extra','work_s')


def profile(folder):
    levels = read(folder/'levels.csv')
    events = read(folder/'events.csv')
    ranks = range(10)
    for table in (events,levels):
        if set(int(r['rank']) for r in table)!=set(ranks):
            raise ValueError(f'wrong rank set in {folder}')
    rows=[]
    for rank in ranks:
        hierarchy=[r for r in levels if int(r['rank'])==rank]
        depth=int(hierarchy[0]['depth'])
        if (depth < 2 or [int(r['level']) for r in hierarchy]!=list(range(depth))
            or any(int(r['depth'])!=depth or r['setup']!='1' for r in hierarchy)):
            raise ValueError(f'unexpected GAMG hierarchy in {folder}')
        local=[r for r in events if int(r['rank'])==rank]
        if [(r['event'],int(r['index'])) for r in local]!=[('solve',1),('solve',2),('solve',3),('total',0)]:
            raise ValueError(f'unexpected solve sequence in {folder}')
        fine=hierarchy[-1]
        coarse=sum(int(r['nnz']) for r in hierarchy[:-1])
        transfer=sum(int(r['interpolation_nnz']) for r in hierarchy)
        totals={k:sum(float(r[k]) for r in local[1:3])
                for k in ('wall_s','user_s','wait_s','collective_s','send_recv_s')}
        work=totals['wall_s']-sum(totals[k] for k in ('wait_s','collective_s','send_recv_s'))
        rows.append(dict(rank=rank,levels=depth,rows=int(fine['rows']),fine=int(fine['nnz']),
                         offdiag=int(fine['offdiag']),ghosts=int(fine['ghosts']),
                         coarse=coarse,transfer=transfer,extra=coarse+transfer,
                         work_s=work,**totals,total_wait_s=float(local[-1]['wait_s'])))
        if any(not math.isfinite(v) or v<0 for v in rows[-1].values()) or min(rows[-1][k] for k in TAGS)<=0:
            raise ValueError('invalid rank profile')
    return rows


def project(mesh,root):
    source=DATA/mesh
    name=(source/'name').read_text().strip()
    control=F.parent/'paired/ptscotch'/(name+'.part')
    geometry(mesh,control)
    flat=list(map(int,control.read_text().split()))
    owners=dict(zip(flat[1::2],flat[2::2]))
    tags={int(g):int(t) for t,g in (line.split() for line in (source/'tags').read_text().splitlines())}
    volume=[int(r.split()[0]) for r in (source/'graph').read_text().splitlines()[1:1+len(tags)]]
    sides=[int(r.split()[0]) for r in (MPI.parent/(mesh+'.surf')).read_text().splitlines()]
    owner=[owners[tags[i]] for i in range(len(tags))]
    rows=[[tags[i],v] for i,v in enumerate(volume)]
    for mode in MODES:
        folder=root/f'pilot-{mesh}-{mode}'/mesh/mode/'ptscotch'
        data=profile(folder)
        for key,share in zip(TAGS,(.10,.20,.32)):
            proxy=[(1-share)*v/sum(volume)+share*s/sum(sides) for v,s in zip(volume,sides)]
            denom=[sum(x for x,r in zip(proxy,owner) if r==j) for j in range(10)]
            peak=max(r[key] for r in data)
            for i,j in enumerate(owner):
                rows[i].append(proxy[i]/denom[j]*data[j][key]/peak)
            for j in range(10):
                estimate=sum(row[-1] for row,r in zip(rows,owner) if r==j)
                if not math.isclose(estimate,data[j][key]/peak,rel_tol=1e-10):
                    raise ValueError('pilot projection failed')
    ref,=[r for r in read(F/'results/maps.csv') if r['mesh']==mesh and r['version']=='ptscotch']
    keys='peak_shared_v peak_shared_e halo edge_halo rank_pairs peak_tets'.split()
    return name, '10 %d\n'%len(tags)+' '.join(ref[k] for k in keys)+'\n'+''.join(
        ' '.join(map(str,row))+'\n' for row in rows)


def generate(mesh,root,base,out):
    name,weights=project(mesh,root)
    work=out/mesh
    work.mkdir(parents=True)
    (work/'weights.txt').write_text(weights)
    part=name+'.part'
    seeds={'fresh':'-', 'joint':F/'joint/chosen/joint'/part, 'peer':F/'joint/peers/independent'/part}
    cmd=[os.environ.get('MPIEXEC','mpiexec'),'-n','10',MPI/'emi-fem','--profile',work/'weights.txt',
         '--joint',F/'joint/models'/(mesh+'.txt'),base/mesh/name,'10','16']
    for label,seed in seeds.items():
        cmd.extend([seed,work/(label+'.part')])
    with (work/'search.log').open('x') as log:
        subprocess.run(cmd,stdout=log,check=True)
    rows=[]
    for line in (work/'search.log').read_text().splitlines():
        if line.startswith('pair='):
            label=list(seeds)[int(line.split()[0].split('=')[1])]
        if line.startswith('stage='):
            fields=dict(x.split('=') for x in line.split())
        if line.startswith('profile_score=') and fields['stage']=='1' and fields['splits']=='0':
            path=work/(label+'.part')
            check=geometry(mesh,path)
            if int(fields['halo'])!=check['halo'] or int(fields['peak_tets'])!=check['max_tets']:
                raise ValueError('inconsistent geometry')
            rows.append(dict(mesh=mesh,seed=label,score=float(line.split('=')[1]),**fields))
    best=min(rows,key=lambda r:r['score'])
    for row in rows:
        row['selected']=row is best
    write(work/'selection.csv',rows)
    (out/'profiled').mkdir(exist_ok=True)
    shutil.copyfile(work/(best['seed']+'.part'),out/'profiled'/part)
    print(best,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('pilots','base','out'):
        parser.add_argument(arg,type=Path)
    parser.add_argument('meshes',choices=CASES,nargs='+')
    args=parser.parse_args()
    for mesh in args.meshes:
        generate(mesh,args.pilots,args.base,args.out)
