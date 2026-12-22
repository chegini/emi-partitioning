# SPDX-License-Identifier: Apache-2.0
from tables import *
ix,pairs=collect()
rows=[]
for m in meshes+['rmtest']:
    for c in cases:
        for a,b,cmp in [('tag','bal','partition'),('base','tag','memory'),('tag','tag','operator'),('bal','bal','operator')]:
            t=c+'mf' if cmp=='operator' else c
            if cmp=='operator' and c not in ('full','aa','c'):continue
            if (m,c,a) not in ix or (m,t,b) not in ix:continue
            r,s=ix[m,c,a],ix[m,t,b]
            assert r['surface']==s['surface'] and r['tetrahedra']==s['tetrahedra']
            if cmp=='partition':
                assert r['sha']==s['sha']
                assert r['cut_before']==s['cut_before']
            ref=np.load(here/m/('log_'+c+'_'+a+'.npz'))
            out=np.load(here/m/('log_'+t+'_'+b+'.npz'))
            rows.append(dict(mesh=m,comparison=cmp,A=c+'_'+a,B=t+'_'+b,membrane_max_mV=float(np.abs(ref['v']-out['v']).max()),disc_max_mV=float(np.abs(ref['gap']-out['gap']).max())))
write('checks.csv',rows)
for k in ('partition','memory','operator'):
    group=[p for p in rows if p['comparison']==k]
    if group:print(k,len(group),max(p['membrane_max_mV'] for p in group),max(p['disc_max_mV'] for p in group))
