# SPDX-License-Identifier: Apache-2.0
import plot
from plot import *
data=list(csv.DictReader(open('halo_blocks.csv')))
rows=[]
for m in meshes+['rmtest']:
    r=dict(mesh=m)
    for o in ('tag','morton'):
        counts=np.loadtxt(here/m/('halo_'+o+'.txt'),dtype=int)
        r[o+'_messages']=int((counts>0).sum())
        r[o+'_KiB']=counts.sum()/128
        r[o+'_max_rank_KiB']=np.max(counts.sum(0)+counts.sum(1))/128
        z=np.array([float(i[o+'_us']) for i in data if i['mesh']==m])
        assert z.shape==(11,) and np.all(z>0)
        r[o+'_us']=np.median(z);r[o+'_p25']=np.quantile(z,.25);r[o+'_p75']=np.quantile(z,.75)
    for k in ('KiB','messages','max_rank_KiB','us'):r['pct_'+k]=100*(r['morton_'+k]/r['tag_'+k]-1)
    rows.append(r)
write('halo_summary.csv',rows)
page(800)
text(34,40,'Sharing extracellular vertex values across MPI ranks',21,navy,True)
text(34,83,'Isolated MPI test   ·   One Mac   ·   10 ranks   ·   Original meshes   ·   Tag partitioning → Morton balancing',12.3,grey)
heads=[(192,'Total payload (KiB)','KiB'),(612,'Directed rank pairs','messages'),(982,'Exchange time (µs)','us')]
for x,t,k in heads:text(x,139,t,13,blue,True)
line(166)
for j,r in enumerate(rows):
    y=200+62*j
    text(34,y+10,r['mesh'].upper(),11.4,navy,True)
    for x,t,k in heads:
        u,v=r['tag_'+k],r['morton_'+k]
        fmt=',d' if k=='messages' else ',.1f'
        text(x,y,format(u,fmt)+' → '+format(v,fmt),11.7,navy)
        change(x+310,y,u,v)
        d=r['pct_'+k]
        scale=145/max(100,max(abs(a['pct_'+k]) for a in rows))
        rect(x,y+21,310,3,light);rect(x+155,y+21,1,16,grey)
        rect(x+155,y+21,scale*d,10,green if d<0 else rust)
line(629)
text(34,658,'One double per shared bath vertex goes from the lowest participating rank to each other rank that needs it.',11.6,navy,True)
text(34,693,'Each directed rank pair uses one prepacked MPI message. Each column scales its bars independently.',11,grey)
text(34,728,'Times are medians of 11 blocks of 40 exchanges, using the slowest rank per block and alternating the order of the partitions.',11,grey)
text(34,763,'This test excludes packing, PETSc, membrane coupling and solver work. It measures local MPI exchange on the replayed partitions.',11,grey)
plot.fig.savefig(out/'Halo.png',dpi=160);plot.fig.savefig(out/'Halo.pdf');plot.fig.savefig(here/'halo-preview.png',dpi=75)
