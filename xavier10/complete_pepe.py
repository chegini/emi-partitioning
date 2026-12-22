# SPDX-License-Identifier: Apache-2.0
# Keep the raw mapping separate. Use only if PT-SCOTCH left ranks empty.
from pathlib import Path
import collections
for d in map(Path,['pepe','pepe_H10']):
 p=d/(d/'name').read_text()
 if p.with_suffix('.part').exists():continue
 orig=p.with_suffix('.part.unused-ranks')
 a=list(map(int,orig.read_text().split()));rank=dict(zip(a[1::2],a[2::2]))
 assert len(rank)==20 and all(rank[t]==rank[t^1] for t in rank)
 groups=sorted(t for t in rank if t%2==0);assert len(groups)==10
 free=iter(sorted(set(range(10))-set(rank.values())))
 used=set();edits=[]
 for t in groups:
  if rank[t] in used:
   x=next(free);edits.append(f'{t} and {t+1} moved from {rank[t]} to {x}.');rank[t]=rank[t+1]=x
  used.add(rank[t])
 assert used==set(range(10))
 (d/'repair.txt').write_text('Paired-tag control for ten nonempty ranks.\n'+'\n'.join(edits)+'\n')
 p.with_suffix('.part').write_text('40\n'+''.join(f'{t}\n{rank[t]}\n' for t in sorted(rank)))
