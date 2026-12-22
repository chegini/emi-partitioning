# SPDX-License-Identifier: Apache-2.0
"""Geometry-only sensitivity analysis with the reference rank load ceilings."""
import random
from collections import Counter
from freeze import CASES, DATA, PT, filename, geometry, write, read, argparse, Path


class Graph:
    def __init__(self,m):
        root=DATA/m
        self.m=m
        lines=(root/'graph').read_text().splitlines()
        n,total,k=map(int,lines[0].split())
        self.n=n
        self.w=[int(r.split()[0]) for r in lines[1:n+1]]
        self.s=[int(r.split()[0]) for r in (DATA/'load_v2'/(m+'.surf')).read_text().splitlines()]
        self.tags=dict(tuple(map(int,r.split())) for r in (root/'tags').read_text().splitlines())
        self.nets=[]
        self.inc=[set() for _ in range(n)]
        for idx,r in enumerate(lines[n+1:]):
            size,count,*groups=map(int,r.split())
            if size!=len(groups) or len(set(groups))!=size:raise ValueError('bad net')
            self.nets.append((count,groups))
            for g in groups:self.inc[g].add(idx)
        if sum(self.w)!=total or k!=len(self.nets) or len(self.s)!=n:
            raise ValueError('invalid graph')
        self.control=geometry(m,PT/filename(m))
        self.caps=(self.control['max_tets'],self.control['max_sides'])

    def measure(self,p):
        if len(p)!=self.n or set(p)!=set(range(10)):raise ValueError('invalid partition')
        t=[0]*10; f=[0]*10
        for g,i in enumerate(p):
            t[i]+=self.w[g]; f[i]+=self.s[g]
        h=sum(w*(len({p[g] for g in ids})-1) for w,ids in self.nets)
        return t,f,h

    def refine(self,seed):
        p=seed.copy()
        t,s,h=self.measure(p)
        cap,faces=self.caps
        def over(v,f):
            return max(0,v-cap)*faces+max(0,f-faces)*cap
        # The first priority repairs overload. Once feasible, a move can
        # only decrease the number of copies and must preserve both caps.
        excess=sum(map(over,t,s))
        rng=random.Random(20261222)
        counts=[Counter(p[g] for g in groups) for w,groups in self.nets]
        for sweep in range(10):
            changed=False
            members=[set() for _ in range(10)]
            for g,r in enumerate(p):members[r].add(g)
            order=list(range(self.n));rng.shuffle(order)
            for i in order:
                a=p[i]
                neighbors={r for z in self.inc[i] for r in counts[z] if r!=a}
                best=(0,0)
                for b in sorted(neighbors):
                    for j in [-1]+sorted(members[b]):
                        dv=self.w[i]-(self.w[j] if j>=0 else 0)
                        df=self.s[i]-(self.s[j] if j>=0 else 0)
                        if t[a]<=dv or t[b]<=-dv:continue
                        if not excess and (max(t[a]-dv,t[b]+dv)>cap or max(s[a]-df,s[b]+df)>faces):
                            continue
                        delta=(over(t[a]-dv,s[a]-df)+over(t[b]+dv,s[b]+df)
                               -over(t[a],s[a])-over(t[b],s[b]))
                        if delta>best[0]:continue
                        # A net touching both exchanged tags keeps its multiplicities.
                        left=self.inc[i];right=self.inc[j] if j>=0 else set()
                        dh=0
                        for z in left^right:
                            u,v=(a,b) if z in left else (b,a)
                            dh+=self.nets[z][0]*((v not in counts[z])-(counts[z][u]==1))
                        if (delta,dh)<best:
                            best=(delta,dh)
                            choice=b,j,dv,df
                if best==(0,0):continue
                b,j,dv,df=choice
                for g,u,v in ((i,a,b),(j,b,a)):
                    if g<0:continue
                    p[g]=v
                    members[u].remove(g);members[v].add(g)
                    for z in self.inc[g]:
                        c=counts[z];c[u]-=1;c[v]+=1
                        if not c[u]:del c[u]
                t[a]-=dv;t[b]+=dv;s[a]-=df;s[b]+=df
                excess+=best[0];h+=best[1];changed=True
            if not changed:break
        if self.measure(p)!=(t,s,h) or excess!=sum(map(over,t,s)):
            raise ValueError('incremental update disagrees with full recomputation')
        return p

    def compare(self,out):
        root=DATA/self.m
        pt=[]
        for i,row in enumerate((root/'trials').read_text().splitlines()):
            p=list(map(int,row.split()))
            t,s,h=self.measure(p)
            if max(t)<=self.caps[0] and max(s)<=self.caps[1]:
                pt.append((h,i,p))
        ref,trial,base=min(pt)
        if ref!=self.control['halo'] or len((root/'trials').read_text().splitlines())!=96:
            raise ValueError('baseline mismatch')
        seeds={'PT':base,'halo':list(map(int,(root/'new').read_text().split())),
               'matched':list(map(int,(DATA/'matched'/self.m).read_text().split())),
               'work':list(map(int,(DATA/'load_v2'/(self.m+'.assignment')).read_text().split()))}
        options=[]
        for label,p in seeds.items():
            for kind,x in [('start',p),('refined',self.refine(p))]:
                if kind=="refined" and x==p: continue
                t,s,h=self.measure(x)
                if max(t)<=self.caps[0] and max(s)<=self.caps[1]:
                    options.append((h,max(t),max(s),label,kind,x))
        halo,tets,sides,label,kind,x=min(options)
        dest=out/filename(self.m)
        with dest.open('x') as stream:
            print(2*len(self.tags),file=stream)
            for tag,g in sorted(self.tags.items()):
                print(tag,x[g],sep='\n',file=stream)
        check=geometry(self.m,dest)
        if (check['halo'],check['max_tets'],check['max_sides'])!=(halo,tets,sides):
            raise ValueError('exported geometry mismatch')
        return dict(mesh=self.m,eligible=len(pt),trial=trial,seed=label,stage=kind,
                    PT_tets=self.caps[0],tets=tets,PT_sides=self.caps[1],sides=sides,
                    PT_halo=ref,halo=halo,halo_change_pct=100*(halo/ref-1),
                    moved=sum(u!=v for u,v in zip(x,seeds[label])))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    folder=p.parse_args().out
    folder.mkdir(exist_ok=False)
    rows=[]
    for mesh in CASES:
        row=Graph(mesh).compare(folder)
        print(row,flush=True)
        rows.append(row)
    write(folder/'geometry.csv',rows)
