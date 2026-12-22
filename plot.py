# SPDX-License-Identifier: Apache-2.0
from tables import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_pdf import PdfPages
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans'})
out=here/'results';out.mkdir(exist_ok=True)
navy='#102f43';grey='#496375';rule='#cddde4';blue='#1e659d';green='#007b6e';rust='#AC4629';light='#e8f0f3'
ix,pairs=collect()
un,unpairs=collect('')
def page(H=850):
    global fig,ax
    fig=plt.figure(figsize=(14,H/100));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,1400),ylim=(H,0));ax.axis('off')
def text(x,y,s,size=11.2,c=navy,b=False,a='left'):
    ax.text(x,y,s,ha=a,va='center',color=c,fontsize=size,weight='bold' if b else 'normal')
def rect(x,y,w,h,c):ax.add_patch(Rectangle((x,y-h/2),w,h,facecolor=c,lw=0))
def line(y):rect(34,y,1332,1.3,rule)
def save(name):
    fig.savefig(out/(name+'.png'),dpi=160);fig.savefig(here/'preview.png',dpi=75) if name in ('Communication',) else None;fig.savefig(out/(name+'.pdf'));book.savefig(fig);plt.close(fig)
def change(x,y,a,b):
    if a and b:
        d=100*(b/a-1)
        text(x,y,('0.0%' if abs(d)<.05 else ('%+.1f%%'%d).replace('-','−')),11.4,grey if abs(d)<.05 else rust if d>0 else green,True,'right')
    else:text(x,y,'—',12,grey,False,'right')
def metric(r,k):
    return r.get(k) if r else None
def group(title,sub,c1,c2,key1,key2,notes,stem,fmt1,fmt2):
    more=36 if ('rmtest','p1','bal') in ix else 0
    page(838+more)
    text(34,40,title,21,navy,True)
    text(34,82,sub,12,grey)
    for i,c in enumerate([c1,c2]):
        x=190+607*i
        text(x,134,c,14,blue,True)
        text(x+330,166,'Tag',10.8,grey,True,'right')
        text(x+456,166,'Morton',10.8,navy,True,'right')
        text(x+563,166,'Change',10.8,grey,True,'right')
    for j,k in enumerate(['p1','aamf']):
        y=198+(267+more)*j
        line(y-13)
        text(34,y+10,'P1' if j==0 else 'Adaptive P2, matrix-free',12.4,blue if j==0 else green,True)
        for i,key in enumerate([key1,key2]):
            x=190+607*i
            for n,m in enumerate(meshes+(['rmtest'] if not j and more else [])):
                yy=y+44+n*36
                if i==0:text(34,yy,m.upper(),11.4,navy,True)
                a,b=[metric(ix.get((m,k,mode)),key) for mode in ('tag','bal')]
                if a and b:
                    delta=(b/a-1)*100
                    rect(x+115,yy,1,23,'#9bafb9')
                    rect(x+115,yy,delta*bar_scale[i],12,green if delta<0 else rust)
                for pos,v in [(330,a),(456,b)]:text(x+pos,yy,(fmt1 if not i else fmt2).format(v) if v is not None else '—',11.4,grey if pos==330 else navy,pos==456,'right')
                change(x+563,yy,a,b)
    line(712+more)
    for j,s in enumerate(notes):text(34,740+more+32*j,s,10.8,grey)
    save(stem)
def scales(keys):
    return [100/max(20,max([abs(p['change_pct_'+key]) for p in pairs if p['case'] in ['p1','aamf']]+[0])) for key in keys]
def specific(m,baseline=False):
    page(825);title=m.upper()
    text(34,43,'Peak memory per MPI rank on '+title,22,navy,True)
    text(34,84,'PETSc   ·   10 MPI ranks   ·   2 × 10 µs   ·   '+('MR !595 vs. local build with Morton balancing' if baseline else 'Tag partitioning vs. Morton balancing on the same local build'),12.6,grey)
    def section(y,t,f,l,c):
        text(34,y,t,14,c,True)
        for x,s,color in [(1060,f,grey),(1228,l,navy),(1362,'Change',grey)]:text(x,y,s,11.8,color,True,'right')
        line(y+26)
    n=ix[m,'p1','bal']['tetrahedra']
    section(148,f'Original mesh   ·   {n:,} tetrahedra (MiB)','!595' if baseline else 'Tag','Morton',blue)
    section(503,'Effect of coarsening with balancing enabled (MiB)' if baseline else 'Coarsened mesh (MiB)','Original' if baseline else 'Tag','Coarsened' if baseline else 'Morton',green)
    vals=[]
    for j,c in enumerate(cases):
        a,b=((c,'tag'),(c,'bal')) if not baseline else (((c.replace('mf',''),'base'),(c,'bal')) if j<5 else ((c.replace('c','aa'),'bal'),(c,'bal')))
        vals.append([metric(ix.get((m,*k)),'peak_MiB') for k in (a,b)])
    scale=475/max(v for row in vals for v in row if v)
    for j,(a,b) in enumerate(vals):
        y=205+j*54 if j<5 else 560+(j-5)*54
        text(34,y,label[j],11.8)
        if a:rect(448,y-7,scale*a,12,'#bfd0da')
        if b:rect(448,y+7,scale*b,12,blue if j<5 else green)
        for x,v in [(1060,a),(1228,b)]:text(x,y,f'{v:,.1f}' if v else '—',12,grey if x==1060 else navy,x==1228,'right')
        change(1362,y,a,b)
    line(663)
    co=metric(ix.get((m,'cmf','bal')),'tetrahedra') or metric(ix.get((m,'c','bal')),'tetrahedra')
    p0,p1=[ix[m,'p1',mode] for mode in ['tag','bal']]
    text(34,696,'Tetrahedra per rank on the original mesh     '+f"{p0['min_tets']:,}–{p0['max_tets']:,}   →   {p1['min_tets']:,}–{p1['max_tets']:,}",12,navy,True)
    text(34,730,(f'Coarsening retained {co:,} tetrahedra ({100*(1-co/n):.2f}% fewer).   ' if co else '')+'A dash means no verified measurement.',11.2,grey)
    text(34,763,('The top comparison includes memory optimizations and balancing. Each P2 baseline is assembled.' if baseline else 'Both runs use identical solver options and meshes. Only extracellular balancing changes.'),11.2,grey)
    text(34,796,'Highest peak RSS across 10 ranks, including setup and output. One profiled run per case. Negative changes indicate savings.',11.2,grey)
    save(title+('_combined' if baseline else '_partition'))
if __name__=="__main__":
 with PdfPages(out/'Partition_study.pdf') as book:
    for comm in [True,False]:
        keys=['all_MiB','max_scatter_s'] if comm else ['peak_MiB','footprint_MiB']
        bar_scale=scales(keys)
        group('PETSc communication with Morton balancing' if comm else 'Peak memory with Morton balancing',
              'Original meshes   ·   10 MPI ranks on one Mac   ·   2 × 10 µs   ·   Same executable and solver in each pair',
              'Logged message volume (MiB)' if comm else 'Highest peak RSS per rank (MiB)',
              'Slowest rank in vector scatter (s)' if comm else 'Highest macOS memory footprint per rank (MiB)',*keys,
              ['Left bars indicate decreases and right bars indicate increases relative to tag partitioning. Each metric has its own scale.',
               'Volume uses half the sum of PETSc send and receive bytes across all ranks. Scatter time includes packing, copies and waiting.' if comm else 'RSS counts resident memory. macOS accounts for compressed pages differently in its separate footprint measure.',
               'One profiled run per configuration, including setup and output. A dash means no verified measurement.' ],'Communication' if comm else 'Memory','{:,.1f}','{:.3f}' if comm else '{:,.1f}')
    for m in meshes+['rmtest']:
        if (m,'p1','bal') in ix:
            specific(m)
            if (m,'p1','base') in ix and (m,'aa','base') in ix:specific(m,True)
