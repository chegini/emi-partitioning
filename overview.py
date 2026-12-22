# SPDX-License-Identifier: Apache-2.0
import plot
from plot import *
def overview(c):
    names=meshes+(['rmtest'] if ('rmtest',c,'bal') in ix else [])
    shift=64*(len(names)-6)
    page(701+shift)
    text(34,40,('P1' if c=='p1' else 'Adaptive matrix-free P2')+'   /   Cost of Morton balancing',21,navy,True)
    text(34,82,'PETSc   ·   Original meshes   ·   10 MPI ranks   ·   2 × 10 µs   ·   Each pair shows tag partitioning → Morton balancing',12.1,grey)
    heads=[('Peak RSS / rank (MiB)','peak_MiB','{:,.0f}'),('Message volume (MiB)','all_MiB','{:,.0f}'),('Scatter time (s)','max_scatter_s','{:.3f}')]
    for j,(name,k,fmt) in enumerate(heads):
        x=354+j*408
        text(x,134,name,13,blue,True,'center')
        text(x,166,'Decrease    |    Increase',10,grey,False,'center')
    line(190)
    for i,m in enumerate(names):
        y=224+i*64
        text(34,y+10,m.upper(),11.4,navy,True)
        for j,(name,k,fmt) in enumerate(heads):
            x=354+j*408
            a,b=[metric(ix.get((m,c,o)),k) for o in ('tag','bal')]
            if not (a and b):
                text(x,y,'—',12,grey,False,'center')
                continue
            d=100*(b/a-1)
            text(x-25,y,fmt.format(a)+' → '+fmt.format(b),11.7,navy,False,'center')
            change(x+155,y,a,b)
            rect(x-125,y+21,250,3,light);rect(x,y+21,1,16,grey)
            rect(x,y+21,d*1.25,10,green if d<0 else rust)
    line(593+shift)
    text(34,619+shift,'Bars show percent change on a common scale from −100% to +100%. Each configuration ran once with PETSc logging.',11.1,grey)
    text(34,649+shift,'Traffic is half the sum of logged send and receive bytes. Scatter time is the maximum across ranks, including packing and waits.',11.1,grey)
    text(34,679+shift,'All ranks shared one Mac. These timings do not predict network performance. Memory pressure can affect peak resident size.',11.1,grey)
    plot.fig.savefig(out/(c+'_overview.png'),dpi=160);plot.fig.savefig(out/(c+'_overview.pdf'));plot.fig.savefig(here/(c+'_preview.png'),dpi=75);plt.close(plot.fig)
overview('p1');overview('aamf')
