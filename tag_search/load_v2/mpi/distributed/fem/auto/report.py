# SPDX-License-Identifier: Apache-2.0
"""Check partition budgets and solver equivalence before aggregating trials."""
import argparse
from hashlib import sha256
from pathlib import Path
import shutil
from statistics import median

from choose import CASES, MODES, DATA, F, SEEDS, geometry, rank_seeds, read, write, prepare
from search import profile
from summarize import metrics, diff

ORDER=('ptscotch','static','front')
METRICS=('mean_wait_s','peak_wait_s','peak_solve_s','peak_MiB','payload_MiB','messages',
         'iterations','peak_hierarchy','peak_fine','peak_extra','peak_pair_vertices',
         'peak_amg_offdiag','peak_step_rows','seconds')


def part(mesh,folder):
    name=(DATA/mesh/'name').read_text().strip()+'.part'
    return folder/name


def loads(row,path):
    values=list(map(int,path.read_text().split()))
    tags=dict(zip(values[1::2],values[2::2]))
    inputs=read(row)
    result=[[0,0] for _ in range(10)]
    for tag in inputs:
        rank=tags[int(tag['tag'])]
        for t in (0,1):
            result[rank][t]+=int(tag[f'rising_{t+1}'])
    return result


def peak_pair(mesh,path):
    # Independent serial check of unordered vertex pair counts.
    data=DATA/mesh
    ids=dict(tuple(map(int,x.split())) for x in (data/'tags').read_text().splitlines())
    v=list(map(int,path.read_text().split()))
    owners={ids[t]:r for t,r in zip(v[1::2],v[2::2])}
    lines=(data/'graph').read_text().splitlines()
    n=int(lines[0].split()[0])
    pairs={}
    for line in lines[1+n:]:
        size,count,*groups=map(int,line.split())
        ranks=sorted({owners[g] for g in groups})
        for i,a in enumerate(ranks):
            for b in ranks[i+1:]:
                pairs[a,b]=pairs.get((a,b),0)+count
    return max(pairs.values())


def audit(root,mesh):
    folder=root/'maps/search'/mesh
    name=(DATA/mesh/'name').read_text().strip()+'.part'
    winner,scores=rank_seeds(mesh,name,read(F/'wait/results/runs.csv'))
    frozen=read(folder/'selection.csv')
    if frozen!=[{k:str(v) for k,v in row.items()} for row in scores]:
        raise ValueError('inconsistent archived scores')
    pilots=prepare(mesh,root/'pilot'/(mesh+'.csv'))
    paths={v:part(mesh,SEEDS[v] if v=='ptscotch' else root/'maps'/v) for v in ORDER}
    pairs={v:peak_pair(mesh,p) for v,p in paths.items()}
    for v,n in (('static',2),('front',4)):
        rows=[tuple(map(int,x.split())) for x in (folder/(v+'.txt')).read_text().splitlines()]
        if rows!=[(len(pilots),n-2)]+[row[:n] for row in pilots]:
            raise ValueError('unexpected pilot file')
        data=[]
        for line in (folder/(v+'.log')).read_text().splitlines():
            if line.startswith('stage='):
                data.append(dict(field.split('=') for field in line.split()))
            if line.startswith('peak_pair='):
                data[-1].update(dict(field.split('=') for field in line.split()))
        a,b=data
        for k,limit in [('peak_pair',1),('peak_bytes',1),('peak_tets',1.01),
                        ('peak_sides',1.01),('peak_shared_v',1.01),('peak_shared_e',1.01),
                        ('pairs',1),('membrane_cut',1),('halo',1.005),('edge_halo',1.005)]:
            if int(b[k])>limit*int(a[k])+1e-8:
                raise ValueError('violated guard '+k)
        if int(b['splits']) or float(b['objective'])>float(a['objective'])+1e-10:
            raise ValueError('invalid refinement')
        if geometry(mesh,paths[v])['halo']!=int(b['halo']) or pairs[v]!=int(b['peak_pair']):
            raise ValueError('inconsistent graph counts')
    hashes={v:sha256(p.read_bytes()).hexdigest() for v,p in paths.items()}
    hits={v:loads(root/'pilot'/(mesh+'.csv'),p) for v,p in paths.items()}
    return scores,hashes,hits,pairs


def layout(folder,mesh,mode,t,r,hits):
    info=profile(folder)
    layouts=read(folder/'layout.csv')
    levels=read(folder/'levels.csv')
    if len(layouts)!=10:
        raise ValueError('incomplete layout')
    for j,(row,local) in enumerate(zip(info,layouts)):
        if j!=int(local['rank']):
            raise ValueError('unexpected rank')
        row['peak_MiB']=int(local['rss_bytes'])/2**20
        row['amg_offdiag']=sum(int(a['interpolation_offdiag'])+
                              (int(a['offdiag']) if int(a['level'])+1<int(a['depth']) else 0)
                              for a in levels if int(a['rank'])==j)
        for k in (1,2):
            row[f'rising_{k}']=hits[j][k-1]
            row[f'rows_{k}']=int(local[f'step{k}'])
            row[f'edges_{k}']=row[f'rows_{k}']-row['rows']
            if row[f'edges_{k}']<0:
                raise ValueError('negative edge count')
    if max(sum(x[f'edges_{k}'] for x in info) for k in (1,2))!=int(r['active_max']):
        raise ValueError(f'edge count mismatch {mesh} {mode} {t}')
    if max(x['peak_MiB'] for x in info)!=float(r['peak_MiB']):
        raise ValueError('RSS mismatch')
    return info


def account(root,meshes,runs):
    pilot={r['mesh']:r for r in read(root/'pilot.csv')}
    search={}
    for line in (root/'generation.log').read_text().splitlines():
        mesh,seed,method,elapsed,halo,digest=line.split()
        path=part(mesh,root/'maps'/method)
        if not sha256(path.read_bytes()).hexdigest().startswith(digest):
            raise ValueError('mismatched generation log')
        search[mesh,method]=float(elapsed)
    out=[]
    for mesh in meshes:
        data=[r for r in runs if r['mesh']==mesh and r['case']=='adaptive']
        if (pilot[mesh]['case']!='p1' or pilot[mesh]['steps']!='2'
              or pilot[mesh]['revision']!=data[0]['revision']):
            raise ValueError('mismatched pilot launch')
        times={v:median(float(r['seconds']) for r in data if r['version']==v) for v in ORDER}
        pilot_s=float(pilot[mesh]['seconds'])
        static=times['static']+search[mesh,'static']
        front=times['front']+search[mesh,'front']+pilot_s
        out.append(dict(mesh=mesh,changed=data[0]['pilot_changed_map'],pilot_s=pilot_s,
                        static_search_s=search[mesh,'static'],front_search_s=search[mesh,'front'],
                        static_run_s=times['static'],front_run_s=times['front'],
                        static_total_s=static,front_total_s=front,pilot_extra_s=front-static))
    return out


def analyze(root,meshes):
    runs=[]; ranks=[]; scores=[]; changes=[]; comparisons=[]; pilots=[]
    for mesh in meshes:
        choices,hashes,hits,pairs=audit(root,mesh)
        scores.extend(choices)
        changed=hashes['front']!=hashes['static']
        n=3 if mesh in CASES[:3] else 1
        for mode in MODES:
            for t in range(1,n+1):
                stem=f'{mesh}-{mode}-{t}'
                rows=read(root/(stem+'.csv'))
                start=(t-1+CASES.index(mesh)+MODES.index(mode))%3
                if ([r['version'] for r in rows]!=list(ORDER[start:]+ORDER[:start])
                        or len({r['active_max'] for r in rows})!=1):
                    raise ValueError('invalid or incomplete triplet')
                values={}
                for j,r in enumerate(rows):
                    v=r['version']
                    if ((r['mesh'],r['case'],int(r['repeat']),int(r['order']))!=(mesh,mode,t,j+1)
                            or r['steps']!='2' or r['voltage_ok']!='True'
                            or not all(0<=float(r[k])<.001 for k in ('max_vm_diff_mV','max_disc_diff_mV',
                                                                    'previous_vm_mV','previous_disc_mV'))):
                        raise ValueError('bad run')
                    path=root/stem/mesh/mode/v
                    info=layout(path,mesh,mode,t,r,hits[v])
                    ranks.extend(dict(mesh=mesh,case=mode,trial=t,version=v,**x) for x in info)
                    m=metrics(info)
                    m.update(peak_amg_offdiag=max(x['amg_offdiag'] for x in info),
                             peak_step_rows=max(max(x['rows_1'],x['rows_2']) for x in info),
                             peak_pair_vertices=pairs[v])
                    values[v]=dict(**r,**m,part_sha256=hashes[v],pilot_changed_map=changed)
                    runs.append(values[v])
                    if mode=='adaptive' and t==1:
                        for k in (1,2):
                            load=[x[f'edges_{k}'] for x in info]
                            prior=[x[f'rising_{k}'] for x in info]
                            pilots.append(dict(mesh=mesh,version=v,step=k,active=sum(load),peak=max(load),
                                               sampled_rising=sum(prior),
                                               predicted_rank=prior.index(max(prior)) if sum(prior) else '',
                                               measured_rank=load.index(max(load)) if sum(load) else '',
                                               edges_on_predicted_ranks=sum(e for a,e in zip(prior,load) if a)))
                for a,b in [('front','static'),('static','ptscotch'),('front','ptscotch')]:
                    changes.append(dict(mesh=mesh,case=mode,trial=t,version=a,base=b,pilot_changed_map=changed,
                                        **{k:diff(float(values[b][k]),float(values[a][k])) for k in METRICS}))
            for a,b in [('front','static'),('static','ptscotch'),('front','ptscotch')]:
                group=[r for r in changes if (r['mesh'],r['case'],r['version'],r['base'])==(mesh,mode,a,b)]
                comparisons.append(dict(mesh=mesh,case=mode,version=a,base=b,pilot_changed_map=changed,trials=n,
                                        **{k:median(r[k] for r in group) for k in METRICS}))
    if len({r['revision'] for r in runs})!=1:
        raise ValueError('mixed builds')
    medians=[]
    for a,b in [('front','static'),('static','ptscotch'),('front','ptscotch')]:
        for mode in (*MODES,'all'):
            group=[r for r in comparisons if r['version']==a and r['base']==b and
                   (mode=='all' or mode==r['case']) and (b!='static' or r['pilot_changed_map'])]
            if group:
                medians.append(dict(version=a,base=b,case=mode,cases=len(group),
                                    **{k:median(r[k] for r in group) for k in METRICS}))
    return dict(runs=runs,ranks=ranks,selection=scores,pilot_check=pilots,changes=changes,
                costs=account(root,meshes,runs),
                comparison=comparisons,medians=medians)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--out',type=Path)
    parser.add_argument('--meshes',choices=CASES,nargs='+',default=CASES)
    args=parser.parse_args()
    tables=analyze(args.root,args.meshes)
    for r in tables['medians']:
        print(r['version'],r['base'],r['case'],r['cases'],*(round(r[k],2) for k in METRICS[:6]))
    if args.out:
        args.out.mkdir(parents=True)
        for k,rows in tables.items():
            write(args.out/(k+'.csv'),rows)
        for folder in ('pilot','maps'):
            shutil.copytree(args.root/folder,args.out/folder)
        for name in ('pilot.csv','generation.log'):
            shutil.copyfile(args.root/name,args.out/name)
