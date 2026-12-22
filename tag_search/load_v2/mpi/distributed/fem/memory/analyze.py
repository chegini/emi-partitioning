# SPDX-License-Identifier: Apache-2.0
"""Audit frozen maps and independently recompute rank predictions and paired changes."""
from statistics import median, stdev
from pathlib import Path
from hashlib import sha256
import argparse
import numpy as np
from calibrate import (ARCHIVE, BASES, CASES, MODES, HERE, geometry, geometry_rows,
                       loads, part, read, train, write)
from report import layout, metrics, peak_pair, diff

ORDER = ('ptscotch','front','memory')
KEYS = ('peak_MiB','peak_hierarchy','peak_extra','peak_solve_s','mean_wait_s',
        'peak_wait_s','payload_MiB','messages','seconds','iterations')
ROOT = HERE/'results'


def audit(mesh, root=ROOT):
    folder = root/'search'/mesh
    log = folder/'refine.log'
    model = train(mesh,root/'controls')
    lines = (folder/'model.txt').read_text().splitlines()
    if lines[0]!='RSS1 10 2' or len(lines)!=10:
        raise ValueError('bad model file')
    for row,line in zip(model,lines[1:]):
        np.testing.assert_allclose(row,np.fromstring(line,sep=' '),rtol=1.e-9,atol=1.e-9)
    stages = []
    for line in log.read_text().splitlines():
        if line.startswith('stage='):
            stages.append(dict(x.split('=') for x in line.split()))
        elif line.startswith(('rss_p1=', 'peak_pair=')):
            stages[-1].update(dict(x.split('=') for x in line.split()))
    a,b = stages
    for k in ('rss_p1','rss_p2','hierarchy_p1','hierarchy_p2','peak_bytes','pairs',
              'membrane_cut','peak_pair','halo','edge_halo','peak_tets','peak_sides',
              'peak_shared_v','peak_shared_e'):
        limit = 1.005 if k in ('halo','edge_halo') else (
            1.01 if k in ('peak_tets','peak_sides','peak_shared_v','peak_shared_e') else 1.)
        if float(b[k])>limit*float(a[k])+1.e-8 or int(b['splits']):
            raise ValueError(f'guard violation {mesh} {k}')
    freeze, = [r for r in read(root/'generation.csv') if r['mesh']==mesh]
    paths = {v:part(mesh,path) for v,path in BASES.items() if v in ORDER}
    paths['memory'] = part(mesh,root/'maps/memory')
    hashes = {v:sha256(p.read_bytes()).hexdigest() for v,p in paths.items()}
    if (hashes['front'],hashes['memory'])!=(freeze['source'],freeze['target']):
        raise ValueError('changed map')
    hits = {v:loads(ARCHIVE/'pilot'/(mesh+'.csv'),p) for v,p in paths.items()}
    predictions = {}
    for version,stage in zip(ORDER[1:],stages):
        geom = geometry(mesh,paths[version])
        if (geom['halo']!=int(stage['halo']) or geom['max_tets']!=int(stage['peak_tets'])
                or peak_pair(mesh,paths[version])!=int(stage['peak_pair'])):
            raise ValueError('serial geometry mismatch')
        x = geometry_rows(log if version=='memory' else ARCHIVE/'maps/search'/mesh/'front.log')
        edges = np.array(hits[version])*model[0]
        for j,c in enumerate(MODES):
            slopes,w,base,bias = model[1+j*4:5+j*4]
            extra = np.maximum(0,base+x@slopes)
            rss = bias+x@w[:4]+extra*w[4]+edges.max(axis=1)*w[5]*j
            hierarchy = extra+x[:,0]
            np.testing.assert_allclose([max(rss),max(hierarchy),edges.max()],
                [float(stage[k]) for k in (f'rss_p{j+1}',f'hierarchy_p{j+1}','active')],rtol=1.e-9)
            predictions[version,c] = (rss,hierarchy,edges*j)
    return hashes,hits,predictions


def analyze(folder,meshes,repeats,models=ROOT):
    results, ranks, paired, summary, variability, validation = [],[],[],[],[],[]
    for mesh in meshes:
        hashes,hits,predictions = audit(mesh,models)
        for case in MODES:
            history = {v:[] for v in ORDER}
            for t in range(1,repeats+1):
                stem = f'{mesh}-{case}-{t}'
                rows = read(folder/(stem+'.csv'))
                i = (CASES.index(mesh)+MODES.index(case)+t-1)%3
                if (tuple(r['version'] for r in rows)!=ORDER[i:]+ORDER[:i]
                        or len({r['active_max'] for r in rows})!=1):
                    raise ValueError(f'incomplete or mismatched trial {stem}')
                values = {}
                for order,r in enumerate(rows,1):
                    v = r['version']
                    # Runs preceding the RMTEST retry used screen.par without overrides.
                    r.setdefault('cg_tol_parab', '1e-8')
                    expected = '1e-10' if (mesh,case)==('rmtest','p1') else '1e-8'
                    if r['cg_tol_parab']!=expected:
                        raise ValueError(f'wrong tolerance {stem}')
                    if ((r['mesh'],r['case'],int(r['repeat']),int(r['order']))!=(mesh,case,t,order)
                        or r['steps']!='2' or r['voltage_ok']!='True'
                        or not all(0<=float(r[k])<.001 for k in
                                   ('max_vm_diff_mV','max_disc_diff_mV','previous_vm_mV','previous_disc_mV'))):
                        raise ValueError(f'bad comparison {stem}')
                    info = layout(folder/stem/mesh/case/v,mesh,case,t,r,hits[v])
                    for rank,x in enumerate(info):
                        ranks.append(dict(mesh=mesh,case=case,trial=t,version=v,**x))
                    run = dict(**r,**metrics(info),part_sha256=hashes[v])
                    results.append(run)
                    history[v].append(run)
                    values[v] = run
                for baseline in ORDER[:2]:
                    paired.append(dict(mesh=mesh,case=case,trial=t,base=baseline,
                        **{k:diff(float(values[baseline][k]),float(values['memory'][k])) for k in KEYS}))
            for v,group in history.items():
                samples = [float(r['peak_MiB']) for r in group]
                variability.append(dict(mesh=mesh,case=case,version=v,n=len(samples),
                    min_MiB=min(samples),median_MiB=median(samples),max_MiB=max(samples),
                    sd_MiB=stdev(samples),cv_pct=100*np.std(samples,ddof=1)/np.mean(samples)))
                if v=='ptscotch':
                    continue
                rss,hierarchy,edges = predictions[v,case]
                data = [x for x in ranks if (x['mesh'],x['case'],x['version'])==(mesh,case,v)]
                actual = np.array([[x[k] for k in ('peak_MiB','edges_1','edges_2')] for x in data])
                actual = np.median(actual.reshape(repeats,10,3),axis=0)
                validation.append(dict(mesh=mesh,case=case,version=v,predicted_MiB=max(rss),
                    measured_MiB=median(samples),rank_mae_MiB=np.mean(abs(actual[:,0]-rss)),
                    predicted_hierarchy=max(hierarchy),measured_hierarchy=median(r['peak_hierarchy'] for r in group),
                    predicted_edges1=edges[:,0].max(),measured_edges1=actual[:,1].max(),
                    predicted_edges2=edges[:,1].max(),measured_edges2=actual[:,2].max()))
            for baseline in ORDER[:2]:
                pairs = [p for p in paired if (p['mesh'],p['case'],p['base'])==(mesh,case,baseline)]
                samples = [p['peak_MiB'] for p in pairs]
                summary.append(dict(mesh=mesh,case=case,base=baseline,n=len(samples),
                       min_pct=min(samples),max_pct=max(samples),lower=sum(x<0 for x in samples),
                       **{k:median(p[k] for p in pairs) for k in KEYS}))
    if len({r['revision'] for r in results+read(ARCHIVE/'runs.csv')})!=1:
        raise ValueError('different executable revisions')
    medians = []
    for baseline in ORDER[:2]:
        for case in (*MODES,'all'):
            rows = [r for r in summary if r['base']==baseline and case in (r['case'],'all')]
            medians.append(dict(case=case,base=baseline,cases=len(rows),
                            **{k:median(r[k] for r in rows) for k in KEYS}))
    regular = [r for r in summary if (r['mesh'],r['case'])!=('rmtest','p1')]
    standard = []
    for baseline in ORDER[:2]:
        for case in (*MODES,'all'):
            rows = [r for r in regular if r['base']==baseline and case in (r['case'],'all')]
            if rows:
                standard.append(dict(case=case,base=baseline,cases=len(rows),
                                **{k:median(r[k] for r in rows) for k in KEYS}))
    return dict(standard=standard,runs=results,ranks=ranks,paired=paired,comparison=summary,variability=variability,
                medians=medians,validation=validation)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('meshes',choices=CASES,nargs='+')
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--models',type=Path,default=ROOT)
    p.add_argument('--trials',type=int,choices=(2,3),default=3)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    for name,rows in analyze(args.folder,args.meshes,args.trials,args.models).items():
        write(args.out/(name+'.csv'),rows)
