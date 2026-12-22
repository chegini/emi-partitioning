# SPDX-License-Identifier: Apache-2.0
import plot
from plot import *
bycase={(p['mesh'],p['case']):p for p in pairs}
page(850)
text(34,40,'Memory and communication after Morton balancing',21,navy,True)
text(34,84,'Change from tag partitioning   ·   Same local PETSc build   ·   10 MPI ranks   ·   2 × 10 µs   ·   One run per configuration',12.1,grey)
for j,(key,name) in enumerate([('peak_MiB','Highest peak RSS per rank'),('all_MiB','PETSc message volume across all ranks')]):
    y=140+j*317
    text(34,y,name,14,blue,True)
    for i,m in enumerate(meshes):text(535+i*150,y, m.upper(),11.4,navy,True,'center')
    line(y+22)
    for k,c in enumerate(cases):
        z=y+47+34*k
        text(34,z,label[k],11.7,navy)
        for i,m in enumerate(meshes):
            x=535+i*150
            if (m,c) not in bycase:
                rect(x-72,z,144,31,'#f3f6f7');text(x,z,'—',11.5,grey,False,'center');continue
            val=bycase[m,c]['change_pct_'+key]
            clr=green if val<0 else rust
            w=min(1.,abs(val)/100)**.6*.38
            shade=tuple(1-w*(1-t) for t in mpl.colors.to_rgb(clr))
            rect(x-72,z,144,31,shade)
            text(x,z,(f'{val:+.1f}%'.replace('-','−') if abs(val)>=.05 else '0.0%'),11.4,navy,True,'center')
line(738)
text(34,765,'Green indicates a decrease, orange an increase. A dash means no verified pair. Each pair uses the same mesh and solver.',11.4,navy,True)
text(34,797,'The two coarsened rows compare both partitions on the same coarsened mesh. All other rows use the original mesh.',11,grey)
text(34,827,'Message volume estimates PETSc payload including setup. All ranks shared one Mac. Compression and swap can affect resident memory.',11,grey)
plot.fig.savefig(out/'Effects.png',dpi=160);plot.fig.savefig(out/'Effects.pdf');plot.fig.savefig(here/'effects-preview.png',dpi=75)
