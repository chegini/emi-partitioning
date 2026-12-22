# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import json
s=Path('emi_source.cc').read_text()
a=s.index('      SCOTCH_Dgraph dual, quotient;')
b=s.index('      return;',s.index('SCOTCH_stratExit(&strat);',a))
# Use reference node IDs directly from the .elem stream
t=s[a:b]
i=t.index('      SF::vector<SCOTCH_Num> eelmloctab')
j=t.index('      t1 = MPI_Wtime()',i)
t=t[:i]+'      auto& eelmloctab = mesh.con;\n'+t[j:]
Path('pt-scotch.inc').write_text(s[:s.index('/**')]+t)
for m in ['pepe','rizzo','robin','kermit','gonzo','animal','rmtest']:
 for coarse in [False,True]:
  jf=Path('..')/m/('log_cmf_tag.json' if coarse else 'log_p1_tag.json')
  if not jf.exists(): continue
  cmd=json.loads(jf.read_text())['command']
  path=Path(cmd[cmd.index('-meshname')+1])
  d=Path(m+('_H10' if coarse else ''))
  d.mkdir(exist_ok=True)
  for suf in ['.pts','.elem','.lon','.intra','.extra']:
   orig=path.with_suffix(suf)
   assert orig.is_file(),orig
   local=d/orig.name
   if not local.exists():local.symlink_to(orig)
   assert local.resolve()==orig.resolve()
  (d/'name').write_text(path.name)
  tags=[list(map(int,path.with_suffix(s).read_text().split()))[1:] for s in ('.intra','.extra')]
  print(d,path.name,len(tags[0]),len(tags[1]),min(sum(tags,[])),sum(1 for v in tags[0] if v%2!=1),sum(1 for v in tags[1] if v%2!=0))
