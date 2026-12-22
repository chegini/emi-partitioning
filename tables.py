# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import numpy as np,json,csv,re
from collections import defaultdict
here=Path(__file__).resolve().parent
meshes='pepe rizzo robin kermit gonzo animal'.split()
cases='p1 full fullmf aa aamf c cmf'.split()
label=['P1','Full P2, assembled','Full P2, matrix-free','Adaptive P2, assembled','Adaptive P2, matrix-free','Adaptive P2, assembled + coarsening','Adaptive P2, matrix-free + coarsening']
def metrics(path):
    d=json.loads(path.read_text())
    m=path.parent
    s=path.with_suffix('.log').read_text(errors='replace')
    aa=re.findall(r'active_edges=(\d+)/(\d+)',s)
    if d['case'].endswith('mf'):assert 'matrix-free tetrahedral' in s
    if d['case'].startswith(('aa','c')):assert aa and max(int(x[0]) for x in aa)>0,(path,aa)
    st=[l.split() for l in (m/path.stem/'par_stats.dat').read_text().splitlines()[2:]]
    it=sum(int(l[4]) for l in st[1:])
    cuts=re.search(r'membrane faces cut (\d+) of (\d+)',s)
    footprint=[int(x)/2**20 for x in re.findall(r'(\d+) +peak memory footprint',s)]
    row=dict(mesh=d['mesh'],case=d['case'],mode=d['mode'],tetrahedra=d['n'],min_tets=d['counts'][0],max_tets=d['counts'][1],peak_MiB=d['peak'],footprint_MiB=max(footprint),wall_s=d['seconds'],iterations=it,active_max=max([int(x[0]) for x in aa] or [0]),cut_before=int(cuts[1]) if cuts else '',membrane_faces=int(cuts[2]) if cuts else '',surface=d['surface'],sha=d['hash'])
    if path.with_suffix('.csv').exists():
        data=defaultdict(list)
        with path.with_suffix('.csv').open() as f:
            for x in csv.DictReader(f):
                if x['Stage Name']=='Main Stage':data[x['Event Name']].append(x)
        for event,key in [('summary','all'),('KSPSolve','solve'),('VecScatterBegin','scatter')]:
            assert len(data[event])==10
            for src,dst,unit in [('Num Messages','messages',2),('Message Length','MiB',2*2**20),('Num Reductions','mean_reductions',10)]:
                row[key+'_'+dst]=sum(float(e[src]) for e in data[event])/unit
        te={e:np.array([float(x['Time']) for x in sorted(data[e],key=lambda x:int(x['Rank']))]) for e in ('VecScatterBegin','VecScatterEnd','KSPSolve')}
        row['max_scatter_s']=max(te['VecScatterBegin']+te['VecScatterEnd'])
        row['max_solve_s']=max(te['KSPSolve'])
    return row
def write(name,rows):
    if not rows:return
    with (here/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
def collect(prefix='log_'):
    allrows=[];pairs=[];index={}
    for m in meshes+['rmtest']:
        for c in cases:
            for mode in ['base','tag','bal']:
                p=here/m/(prefix+c+'_'+mode+'.json')
                if p.exists():
                    row=metrics(p);index[m,c,mode]=row;allrows.append(row)
            if (m,c,'tag') not in index or (m,c,'bal') not in index:continue
            u,v=[index[m,c,mode] for mode in ('tag','bal')]
            assert u['surface']==v['surface'] and u['sha']==v['sha'] and u['tetrahedra']==v['tetrahedra']
            a,b=[np.load(here/m/(prefix+c+'_'+mode+'.npz')) for mode in ('tag','bal')]
            pair=dict(mesh=m,case=c,max_mV=float(np.abs(a['v']-b['v']).max()),gap_mV=float(np.abs(a['gap']-b['gap']).max()),tag_tets=u['max_tets'],bal_tets=v['max_tets'])
            for k in ['peak_MiB','footprint_MiB','iterations','wall_s','all_MiB','all_messages','solve_MiB','solve_messages','max_scatter_s','max_solve_s']:
                if k not in u:continue
                pair['tag_'+k]=u[k];pair['bal_'+k]=v[k];pair['change_pct_'+k]=100*(v[k]/u[k]-1) if u[k] else ''
            pairs.append(pair)
    write(prefix+'runs.csv',allrows);write(prefix+'pairs.csv',pairs)
    return index,pairs
if __name__=='__main__':
    for prefix in ['','log_']:
        ix,pairs=collect(prefix)
        for p in pairs:print(p['mesh'],p['case'],*[round(p[k],2) for k in ['tag_peak_MiB','bal_peak_MiB','change_pct_peak_MiB','change_pct_footprint_MiB','change_pct_all_MiB','change_pct_max_scatter_s'] if k in p],p['max_mV'])
