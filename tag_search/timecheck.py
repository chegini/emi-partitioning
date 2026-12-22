# SPDX-License-Identifier: Apache-2.0
from audit import *
r=[]
for i in range(4):
 for c in ('p1','aamf'):
  a,b=[tables.metrics(Path('paired/rizzo')/f'log_{c}_{k}{i}.json') for k in ('ext','new')]
  assert a['surface']==b['surface'] and a['sha']==b['sha']
  z=dict(case=c,block=i,first='ext' if (i%2==0)==(c=='p1') else 'new')
  for key in ['wall_s','peak_MiB','all_MiB','max_scatter_s','max_solve_s','iterations','all_messages']:
   z['ext_'+key]=a[key];z['new_'+key]=b[key];z['pct_'+key]=pct(b[key],a[key])
  r.append(z)
write('repeat_rizzo',r)
rows=[]
for c in ('p1','aamf'):
 v=[a for a in r if a['case']==c]
 for k in ['wall_s','peak_MiB','all_MiB','max_scatter_s','max_solve_s','iterations','all_messages']:
  x,y=[np.median([z[t+'_'+k] for z in v]) for t in ('ext','new')]
  rows.append(dict(case=c,metric=k,ext=x,new=y,change=pct(y,x)))
  print(c,k,round(x,3),round(y,3),round(pct(y,x),2))
write('medians_rizzo',rows)
