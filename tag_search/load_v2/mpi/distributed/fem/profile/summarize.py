# SPDX-License-Identifier: Apache-2.0
"""Validate paired launches and report structural, MPI and solver outcomes."""
from pathlib import Path
from statistics import median
import sys
import math
import shutil
import hashlib

from search import CASES, F, MODES, DATA, geometry, profile, read, write, project

VERSIONS = ('ptscotch','profiled')
RUNTIME = ('payload_MiB','messages','iterations','peak_MiB','seconds')


def diff(a,b):
    if not math.isfinite(a+b) or a<=0 or b<0:
        raise ValueError(f'bad comparison {a} -> {b}')
    return 100*(b/a-1)


def metrics(rows):
    def peak(key):
        return max(r[key] for r in rows)

    def total(key):
        return sum(r[key] for r in rows)

    return dict(peak_fine=peak('fine'),peak_extra=peak('extra'),peak_ghosts=peak('ghosts'),
                peak_offdiag=peak('offdiag'),peak_hierarchy=max(r['extra']+r['fine'] for r in rows),
                operator_complexity=1+total('coarse')/total('fine'),
                transfer_nnz=total('transfer'),peak_work_s=peak('work_s'),
                peak_solve_s=peak('wall_s'),mean_wait_s=total('wait_s')/10,
                peak_wait_s=peak('wait_s'),wait_fraction=total('wait_s')/total('wall_s'),
                mean_mpi_s=sum(total(k) for k in ('wait_s','collective_s','send_recv_s'))/10,
                mean_total_wait_s=total('total_wait_s')/10)


def compare(probes,runs):
    if len(runs) not in (2,4) or len(probes)!=2:
        raise ValueError('incomplete paired data')
    deltas=[]
    for i in range(1,len(runs)//2+1):
        block=[r for r in runs if int(r['repeat'])==i]
        if len(block)!=2 or {r['version'] for r in block}!=set(VERSIONS) or {r['order'] for r in block}!={'1','2'}:
            raise ValueError('missing or duplicate case')
        a,b=sorted(block,key=lambda r:VERSIONS.index(r['version']))
        if a['active_max']!=b['active_max']:
            raise ValueError('active-edge mismatch')
        for r in block:
            p=probes[r['version']]
            for k in ('revision','mesh','case','version','steps','active_max','messages','iterations','payload_MiB','reductions'):
                if p[k]!=r[k]:
                    raise ValueError(f"probe mismatch {r['mesh']} {r['case']} {r['version']} {k}: {p[k]} vs {r[k]}")
            r['same_hash_as_pilot']=p['trace_sha256']==r['trace_sha256']
            if r['voltage_ok']!='True' or not max(float(r['max_vm_diff_mV']),float(r['max_disc_diff_mV'])) < .001:
                raise ValueError('voltage mismatch')
        deltas.append({k:diff(float(a[k]),float(b[k])) for k in RUNTIME})
    return {k:median(r[k] for r in deltas) for k in RUNTIME}


def predict(weights,part,c):
    ranks=[[0.0]*3 for _ in range(10)]
    raw=list(map(int,part.read_text().split()))
    owner=dict(zip(raw[1::2],raw[2::2]))
    offset=2+3*MODES.index(c)
    for line in weights.splitlines()[2:]:
        columns=line.split()
        group=owner[int(columns[0])]
        for j in range(3):
            ranks[group][j]+=float(columns[offset+j])
    return {k:100*(max(values)-1) for k,values in
            zip(('peak_fine','peak_extra','peak_work_s'),zip(*ranks))}


def report(work,out,meshes):
    records=[]
    ranks=[]
    comparisons=[]
    probes=[]
    archives={k:[] for k in ('events','levels','petsc')}
    summaries=[]
    selections=[]
    predictions=[]
    structural=[]
    for m in meshes:
        name,weights=project(m,work)
        if (work/'maps'/m/'weights.txt').read_text()!=weights:
            raise ValueError('pilot weights changed')
        choices=read(work/'maps'/m/'selection.csv')
        selections.extend(choices)
        best,=[r for r in choices if r['selected']=='True']
        if float(best['score']) != min(float(r['score']) for r in choices):
            raise ValueError('selection mismatch')
        ref,=[r for r in read(F/'results/maps.csv') if r['mesh']==m and r['version']=='ptscotch']
        old=(F/'joint/chosen/joint'/(name+'.part')).read_bytes()
        same=old==(work/'maps/profiled'/(name+'.part')).read_bytes()
        keys='peak_shared_v peak_shared_e halo edge_halo peak_tets peak_sides'.split()
        structural.append(dict(mesh=m,same_as_previous=same,**{k:diff(int(ref[k]),int(best[k])) for k in keys},
                               pairs=diff(int(ref['rank_pairs']),int(best['pairs']))))
        for c in MODES:
            label=dict(mesh=m,case=c)
            pair=read(work/f'pair-{m}-{c}.csv')
            if len(pair)!=(4 if m in ('rizzo','robin','kermit') else 2):
                raise ValueError(f'incomplete repeats: {m} {c}')
            records.extend(pair)
            by_version={}
            costs=[]
            for kind,v in zip(('pilot','check'),VERSIONS):
                path=work/f'{kind}-{m}-{c}'
                row,=read(path.with_suffix('.csv'))
                if (row['mesh'],row['case'],row['version'],row['steps'])!=(m,c,v,'2'):
                    raise ValueError('unexpected pilot')
                by_version[v]=row
                probes.append(row)
                folder=path/m/c/v
                meta=dict(**label,version=v)
                for k,table in archives.items():
                    table.extend(dict(**meta,**r) for r in read(folder/(k+'.csv')))
                details=profile(folder)
                ranks.extend(dict(**meta,**r) for r in details)
                cost=metrics(details)
                costs.append(cost)
                origin = F.parent/'paired/ptscotch' if v=='ptscotch' else work/'maps/profiled'
                part=origin/(name+'.part')
                geometry(m,part)
                if v=='profiled' and part.read_bytes()!=(work/'maps'/m/(best['seed']+'.part')).read_bytes():
                    raise ValueError('wrong map')
                summaries.append(dict(**meta,**cost,**{k:median(float(r[k]) for r in pair if r['version']==v)
                                 for k in RUNTIME},part_sha256=hashlib.sha256(part.read_bytes()).hexdigest()))
            delta=compare(by_version,pair)
            a,b=costs
            comparisons.append(dict(**label,pairs=len(pair)//2,**delta,**{k:diff(a[k],b[k]) for k in a}))
            for k,forecast in predict(weights,part,c).items():
                actual=comparisons[-1][k]
                predictions.append(dict(**label,metric=k,predicted_pct=forecast,measured_pct=actual,
                                        error_pp=forecast-actual))
    if len({r['revision'] for r in records})!=1:
        raise ValueError('mixed builds')
    cols=list(comparisons[0])[3:]
    medians=[]
    for c in (*MODES,'overall'):
        rows=[r for r in comparisons if r['case']==c or c=='overall']
        medians.append(dict(case=c,**{k:median(r[k] for r in rows) for k in cols}))
        print(c, ' '.join(f'{k}={medians[-1][k]:+.2f}' for k in cols))
    out.mkdir(parents=True)
    for k,data in dict(comparison=comparisons,medians=medians,ranks=ranks,runs=records,
                       profiles=probes,absolute=summaries,selection=selections,structural=structural,predictions=predictions,**archives).items():
        write(out/(k+'.csv'),data)
    for m in meshes:
        for filename in ('weights.txt','search.log'):
            dest=out/'search'/m/filename
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(work/'maps'/m/filename,dest)
    shutil.copytree(work/'maps/profiled',out/'profiled')


if __name__=='__main__':
    report(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or CASES)
