# SPDX-License-Identifier: Apache-2.0
"""Validate the frozen selection, paired runs, rank data and voltage checks."""
from statistics import median, mean
from freeze import (filename, read, write, digest, select, PT, CASES, MODES, F, geometry,
                    argparse, Path, math)

PLAN=Path(__file__).parent/'plan'
METRICS=('payload_MiB','messages','peak_MiB','seconds','mean_wait_s','solve_s',
         'iterations','peak_hierarchy','halo','max_tets')
def change(a,b):
    if not (math.isfinite(a+b) and a>0 and b>=0):
        raise ValueError('bad ratio')
    return 100*(b/a-1)

def validate_plan():
    scores,choices=select()
    if read(PLAN/'frozen.csv')!=[{k:str(v) for k,v in x.items()} for x in choices]:
        raise ValueError('choice changed since freeze')
    for r in choices:
        name=filename(r['mesh'])
        if digest(PLAN/r['case']/'selected'/name)!=r['sha256']:
            raise ValueError('frozen map changed')
    return choices

def extract(folder,r):
    events=read(folder/'events.csv')
    levels=read(folder/'levels.csv')
    layout=read(folder/'layout.csv')
    summary=[x for x in read(folder/'petsc.csv') if x['Event Name']=='summary']
    if len(summary)!=10 or any({int(x['rank']) for x in table}!=set(range(10))
                              for table in (events,levels,layout)):
        raise ValueError('incomplete profile')
    for key,label,den in [('messages','Num Messages',2),('payload_MiB','Message Length',2**21)]:
        if not math.isclose(sum(float(x[label]) for x in summary)/den,float(r[key])):
            raise ValueError('profile differs from launch totals')
    ranks=[]
    for i,local in enumerate(layout):
        e=[x for x in events if int(x['rank'])==i and x['event']=='solve']
        hierarchy=[x for x in levels if int(x['rank'])==i]
        if (int(local['rank'])!=i or [int(x['index']) for x in e]!=[1,2,3,4,5] or
            len(hierarchy)!=int(hierarchy[-1]['depth'])):
            raise ValueError('bad solver trace')
        active={f'active_{j}':int(local[f'step{j}'])-int(hierarchy[-1]['rows']) for j in range(1,5)}
        if min(active.values())<0:
            raise ValueError('bad active rows')
        ranks.append(dict(rank=i,peak_MiB=int(local['rss_bytes'])/2**20,
            wait_s=sum(float(x['wait_s']) for x in e[1:]),
            solve_s=sum(float(x['wall_s']) for x in e[1:]),
            hierarchy=sum(int(x['nnz'])+int(x['interpolation_nnz']) for x in hierarchy),**active))
    if (max(sum(x[f'active_{j}'] for x in ranks) for j in range(1,5))!=int(r['active_max'])
        or max(x['peak_MiB'] for x in ranks)!=float(r['peak_MiB'])):
        raise ValueError('rank profile disagrees with solve')
    r.update(mean_wait_s=mean(x['wait_s'] for x in ranks),solve_s=max(x['solve_s'] for x in ranks),
             peak_hierarchy=max(x['hierarchy'] for x in ranks))
    return ranks


def analyze(folder,meshes):
    runs=[]; ranks=[]; changes=[]; comparisons=[]; totals=[]
    for plan in validate_plan():
        mesh,case=plan['mesh'],plan['case']
        if mesh not in meshes: continue
        for t in (1,2):
            stem=f'{mesh}-{case}-{t}'
            rows=read(folder/(stem+'.csv'))
            order=['ptscotch','selected']
            if (t-1+CASES.index(mesh)+MODES.index(case))%2:order.reverse()
            if ([r['version'] for r in rows]!=order or len({r['active_max'] for r in rows})!=1):
                raise ValueError('incomplete pair '+stem)
            pair={}
            for pos,r in enumerate(rows,1):
                v=r['version']
                path=(PT if v=='ptscotch' else PLAN/case/'selected')/filename(mesh)
                if (r['part_sha256']!=digest(path) or r['cg_tol_parab']!=plan['cg_tol_parab']
                    or r['voltage_ok']!='True'
                    or (r['mesh'],r['case'],int(r['steps']),int(r['repeat']),int(r['order']))!=(mesh,case,4,t,pos)
                    or not all(0<=float(r[k])<.001 for k in ('max_vm_diff_mV','max_disc_diff_mV'))):
                    raise ValueError('invalid trial '+stem)
                for x in extract(folder/stem/mesh/case/v,r):
                    ranks.append(dict(mesh=mesh,case=case,trial=t,version=v,**x))
                r.update(geometry(mesh,path))
                pair[v]=r
                runs.append(r)
            changes.append(dict(mesh=mesh,case=case,trial=t,method=plan['method'],
                   **{k:change(float(pair['ptscotch'][k]),float(pair['selected'][k])) for k in METRICS}))
        comparisons.append(dict(mesh=mesh,case=case,method=plan['method'],cg_tol_parab=plan['cg_tol_parab'],
              **{k:median(r[k] for r in changes[-2:]) for k in METRICS}))
    if len({r['revision'] for r in runs})!=1:
        raise ValueError('mismatched builds')
    for scope in ('all','standard'):
        for c in (*MODES,'all'):
            rows=[r for r in comparisons if c in ('all',r['case']) and
                  (scope=='all' or r['cg_tol_parab']=='1e-8')]
            if rows:
                totals.append(dict(scope=scope,case=c,n=len(rows),
                    **{k:median(r[k] for r in rows) for k in METRICS},
                    **{'lower_'+k:sum(r[k]<0 for r in rows) for k in METRICS}))
    return dict(runs=runs,ranks=ranks,paired=changes,comparison=comparisons,medians=totals)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('meshes',choices=CASES,nargs='+')
    args=p.parse_args()
    data=analyze(args.folder,args.meshes)
    args.out.mkdir(exist_ok=False)
    for k,v in data.items():write(args.out/(k+'.csv'),v)
