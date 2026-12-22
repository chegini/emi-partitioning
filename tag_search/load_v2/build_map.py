# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import subprocess,sys,csv,re
for mesh in sys.argv[1:]:
 d=Path(mesh);d.mkdir(exist_ok=True)
 src=Path('..')/mesh
 name=(src/'name').read_text().strip()
 (d/'name').write_text(name)
 g=(src/'graph').read_text().splitlines();n,M,k=map(int,g[0].split())
 data=[list(map(int,l.split())) for l in g[1:n+1]]
 tags=sorted(tuple(map(int,l.split())) for l in (src/'tags').read_text().splitlines())
 face=[int(l.split()[0]) for l in Path(mesh+'.surf').read_text().splitlines()]
 assert sum(face)==int(re.search(r'#elements of emi surfmesh:\s+(\d+)',(src/'log_aamf_new.log').read_text())[1])
 def assess(p):
  assert len(p)==n and set(p)==set(range(10))
  loads=[sum(w for (w,_),r in zip(data,p) if r==j) for j in range(10)]
  faces=[sum(w for w,r in zip(face,p) if r==j) for j in range(10)]
  h=[[0]*10 for i in range(10)]
  for l in g[n+1:]:
   s,w,*nodes=map(int,l.split());r=sorted({p[u] for u in nodes})
   for j in r[1:]:h[r[0]][j]+=w
  return loads,faces,h
 def read(p):return list(map(int,p.read_text().split()))
 trial=int(next(r['best_trial'] for r in csv.DictReader(open('../restarts.csv')) if r['mesh']==mesh))
 ref=list(map(int,(src/'trials').read_text().splitlines()[trial].split()))
 orig=[r for w,r in data];b,_,_=assess(orig)
 p=read(Path(mesh+'.assignment'));a,f,h=assess(p);assert max(a)<=max(b) and sum(a)==M
 for suffix in ['.elem','.lon','.pts','.intra','.extra']:
  path=d/(name+suffix)
  if not path.exists():path.symlink_to((src/(name+suffix)).resolve(strict=True))
 (d/(name+'.part')).write_text(str(2*len(tags))+'\n'+''.join(f'{t}\n{p[u]}\n' for t,u in tags))
 out=subprocess.check_output(['../../pt-scotch/check_maps',str(d/name),str(d)],text=True)
 assert list(map(int,out.split(' loads')[1].split()))==a and read(d/'halo_external.txt')==sum(h,[])
 (d/'verified.log').write_text(out)
 with open(d/'metrics.csv','w') as stream:
  w=csv.writer(stream);w.writerow(['mesh','map','peak_tets','peak_faces','copies','max_joint'])
  for mode,x in [('PT',ref),('old',read(src/'new')),('v2',p)]:
   l,y,t=assess(x);r=[mesh,mode,max(l),max(y),sum(map(sum,t)),round(max(.6*i*10/M+.4*j*10/sum(y) for i,j in zip(l,y)),3)]
   w.writerow(r); print(*r,flush=True)
