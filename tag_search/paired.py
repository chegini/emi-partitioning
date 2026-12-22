# SPDX-License-Identifier: Apache-2.0
from audit import *
import zipfile
def paired():
 with zipfile.ZipFile('Partitions_10r.zip','w',zipfile.ZIP_DEFLATED) as z:
  for m in M:
   d=Path(m)
   name=(d/'name').read_text().strip()+'.part'
   p=parse(Path('matched')/m)
   tags=sorted(tuple(map(int,l.split())) for l in (d/'tags').read_text().splitlines())
   f=d/'balanced'/name;f.parent.mkdir(exist_ok=True)
   f.write_text(str(2*len(tags))+'\n'+''.join(f'{t}\n{p[u]}\n' for t,u in tags))
   tets={int(r['tag']):int(r['tets']) for r in csv.DictReader(open(d/'weights.csv'))}
   for mode,loc in [('matched',f),('new',d/name)]:
    a=parse(loc);assert a[0]==len(a)-1==2*len(tags)
    owner=dict(zip(a[1::2],a[2::2]));assert set(owner)==set(tets) and set(owner.values())==set(range(10))
    ref=parse(Path('matched')/m if mode=='matched' else d/'new')
    assert all(owner[t]==ref[u] for t,u in tags)
    loads=[sum(tets[t] for t,r in owner.items() if r==i) for i in range(10)]
    row=next(i for i in csv.DictReader(open('geometry.csv')) if i['mesh']==m and i['mode']==mode)
    assert min(loads)==int(row['minimum']) and max(loads)==int(row['maximum'])
    z.write(loc,mode+'/'+name)
  z.writestr('README.txt','Local experiments for the six original EMI meshes only, ten ranks. new contains the maps used for PETSc runs. matched contains alternatives with stricter balance constraints, evaluated geometrically only. Neither set is for a coarsened mesh.\n')
def seedstats():
 allrows=[];summary=[]
 for m in M:
  d=Path(m);rows=(d/'graph').read_text().splitlines();n,t,k=map(int,rows[0].split())
  ww,ext=map(list,zip(*(map(int,row.split()) for row in rows[1:n+1])))
  tr=np.loadtxt(d/'trials',dtype=int);assert tr.shape==(96,n)
  assert tr.min()>=0 and tr.max()<10
  P=np.vstack((tr,ext,parse(d/'new'),parse(Path('matched')/m)))
  load=np.array([np.bincount(r,weights=ww,minlength=10) for r in P],int)
  vals=np.zeros(len(P),dtype=int);mask=1<<P;bc=np.array([bin(i).count('1')-1 for i in range(1024)])
  for row in rows[n+1:]:
   s,w,*u=map(int,row.split());vals+=w*bc[np.bitwise_or.reduce(mask[:,u],axis=1)]
  assert vals[96]==sum(parse(d/'halo_ext.txt')) and vals[97]==sum(parse(d/'halo_new.txt'))
  eligible=(load.min(1)>0)&(load.max(1)<=load[96].max())
  ok=np.where(eligible[:96])[0]
  assert len(ok)>0
  winner=ok[vals[ok].argmin()]
  for i in range(96):
   allrows.append(dict(mesh=m,trial=i,original=np.array_equal(tr[i],ext),eligible=eligible[i],minimum=load[i].min(),maximum=load[i].max(),copies=vals[i],KiB=vals[i]/128))
  summary.append(dict(mesh=m,reproduced=np.array_equal(tr[0],ext),unique=len(np.unique(tr,axis=0)),eligible=len(ok),best_trial=winner,original=vals[96],best=vals[winner],new=vals[97],matched=vals[98],pct_new=pct(vals[97],vals[winner]),pct_matched=pct(vals[98],vals[winner]),best_unrestricted=vals[:96][load[:96].min(1)>0].min()))
  print(summary[-1])
 write('seeds',allrows);write('restarts',summary)
if __name__=='__main__':
 paired()
 if len(sys.argv)>1:seedstats()
