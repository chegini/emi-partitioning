# SPDX-License-Identifier: Apache-2.0
from tables import *
x,r=collect('');y,s=collect()
rows=[]
for m in meshes[1:]:
    a=next((p for p in r if p['mesh']==m and p['case']=='p1'),None)
    b=next((p for p in s if p['mesh']==m and p['case']=='p1'),None)
    if a and b:
        d={'mesh':m}
        for k in ('peak_MiB','footprint_MiB'):
            for z,t in zip(('standard','profiled'),[a,b]):
                d[z+'_'+k]=t['change_pct_'+k]
        print(m,*[round(v,1) for v in list(d.values())[1:]])
        for mod in ['tag','bal']:
            assert x[m,'p1',mod]['surface']==y[m,'p1',mod]['surface']
            d[mod+'_max_mV']=float(np.max(np.abs(np.load(here/m/('p1_'+mod+'.npz'))['v']-np.load(here/m/('log_p1_'+mod+'.npz'))['v'])))
        rows.append(d)
write('sensitivity.csv',rows)
