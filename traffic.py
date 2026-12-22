# SPDX-License-Identifier: Apache-2.0
import plot
from plot import *
rows=[]
for p in pairs:
    m=p['mesh'];c=p['case']
    r={'mesh':m,'case':c}
    for o in ['tag','bal']:
        r[o+'_iterations']=p[o+'_iterations']
        r[o+'_MiB_it']=p[o+'_solve_MiB']/p[o+'_iterations']
        r[o+'_messages_it']=p[o+'_solve_messages']/p[o+'_iterations']
    for k in ['MiB_it','messages_it']:
        r['pct_'+k]=100*(r['bal_'+k]/r['tag_'+k]-1)
    rows.append(r)
write('iterations.csv',rows)
sel=[p for p in rows if p['case'] in ['p1','aamf']]
scale=118/max(100,max(abs(p['pct_MiB_it']) for p in sel))
H=310+len(sel)*47
page(H)
text(34,40,'Communication per Krylov iteration',21,navy,True)
text(34,84,'PETSc KSPSolve   ·   10 MPI ranks   ·   2 × 10 µs   ·   Original meshes   ·   Tag partitioning → Morton balancing',12.1,grey)
for x,t in [(34,'Mesh'),(204,'Method'),(485,'Iterations'),(692,'MiB per iteration'),(1042,'Change'),(1160,'Messages per iteration')]:text(x,139,t,12.1,blue,True)
line(163)
for j,p in enumerate(sel):
    y=190+47*j
    if not j or p['mesh']!=sel[j-1]['mesh']:
        text(34,y,p['mesh'].upper(),11.4,navy,True)
        if j:line(y-23)
    text(204,y,'P1' if p['case']=='p1' else 'Adaptive P2, matrix-free',11.1)
    for x,k,fmt in [(485,'iterations',',d'),(692,'MiB_it',',.2f'),(1160,'messages_it',',.1f')]:
        text(x,y,format(p['tag_'+k],fmt)+' → '+format(p['bal_'+k],fmt),11.1)
    rect(887,y,1,20,rule)
    rect(887,y,scale*p['pct_MiB_it'],11,rust if p['pct_MiB_it']>0 else green)
    change(1120,y,p['tag_MiB_it'],p['bal_MiB_it'])
line(H-145)
text(34,H-111,'Bars show the relative change in message volume per outer iteration. Counts aggregate all 10 ranks.',11.4,navy,True)
text(34,H-76,'Each value uses half the PETSc send and receive total within KSPSolve, divided by the outer iteration count for both steps.',11,grey)
text(34,H-42,'One run per configuration on a single Mac. The event includes work within the solver and preconditioner. Only completed pairs appear.',11,grey)
for ext in ('png','pdf'):plot.fig.savefig(out/('Iterations.'+ext),dpi=160)
plot.fig.savefig(here/'it-preview.png',dpi=75)
