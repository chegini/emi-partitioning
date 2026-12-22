# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import sys
d=Path(sys.argv[1]);p=d/(d/'name').read_text()
def load(path):
 x=[int(a) for a in path.read_text().split()];assert x[0]==len(x)-1;return x[1:]
file=p.with_suffix('.part.tmp')
x=load(file);assign=dict(zip(x[::2],x[1::2]))
i=load(p.with_suffix('.intra'));e=load(p.with_suffix('.extra'))
assert len(x)==2*len(assign)==2*(len(i)+len(e)) and set(assign)==set(i+e)
assert set(assign.values())<=set(range(10))
assert all(assign[t-1]==assign[t] for t in i if t-1 in assign)
loads=list(map(int,(d/'gen.log').read_text().split(' loads')[-1].split()))
with p.with_suffix('.elem').open() as f:assert len(loads)==10 and min(loads)>=0 and sum(loads)==int(f.readline())
assert not p.with_suffix('.part').exists()
if min(loads)==0:
 print('INCOMPLETE: unused ranks',sorted(set(range(10))-set(assign.values())))
 file.rename(p.with_suffix('.part.unused-ranks'))
else: file.rename(p.with_suffix('.part'))
