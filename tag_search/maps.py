# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import subprocess,sys
for m in sys.argv[1:]:
 d=Path(m)
 src=Path('../pt-scotch')/m
 name=(src/'name').read_text().strip()
 (d/'name').write_text(name)
 g=(d/'graph').read_text().splitlines();n,M,k=map(int,g[0].split())
 data=[list(map(int,l.split())) for l in g[1:n+1]]
 tags=sorted(tuple(map(int,l.split())) for l in (d/'tags').read_text().splitlines())
 def assess(p):
  assert len(p)==n and set(p)==set(range(10))
  loads=[sum(w for (w,_),r in zip(data,p) if r==j) for j in range(10)]
  a=[[0]*10 for i in range(10)]
  for l in g[n+1:]:
   s,w,*nodes=map(int,l.split());r=sorted({p[u] for u in nodes})
   for j in r[1:]:a[r[0]][j]+=w
  return loads,a
 def read(p):return list(map(int,p.read_text().split()))
 old=[r for w,r in data];b,H=assess(old)
 assert sum(H,[])==read(src/'halo_external.txt')
 (d/'halo_ext.txt').write_bytes((src/'halo_external.txt').read_bytes())
 for mode in (['new','tight'] if m=='rizzo' else ['new']):
  p=read(d/mode);a,h=assess(p);assert max(a)<=max(b) and sum(a)==M
  dst=d if mode=='new' else d/'strict'
  dst.mkdir(exist_ok=True)
  for suffix in ['.elem','.lon','.pts','.intra','.extra']:
   path=dst/(name+suffix)
   if not path.exists():path.symlink_to((src/(name+suffix)).resolve(strict=True))
  (dst/(name+'.part')).write_text(str(2*len(tags))+'\n'+''.join(f'{t}\n{p[u]}\n' for t,u in tags))
  out=subprocess.check_output(['../pt-scotch/check_maps',str(dst/name),str(dst)],text=True)
  assert list(map(int,out.split(' loads')[1].split()))==a and read(dst/'halo_external.txt')==sum(h,[])
  (dst/'verified.log').write_text(out);(d/('halo_'+mode+'.txt')).write_bytes((dst/'halo_external.txt').read_bytes())
  print(m,mode,min(a),max(a),sum(map(sum,h)),round(100*(sum(map(sum,h))/sum(map(sum,H))-1),2),flush=True)
