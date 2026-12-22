# SPDX-License-Identifier: Apache-2.0
from compare import read,M,write,meta
from pathlib import Path
import statistics as st
import sys,math
from tables import metrics
def run(final=False):
 old=read('../comparison_best.csv')
 rows=[]
 for r in old:
  m=r['mesh'];c=r['case']
  p=Path(m)/('log_'+c+'_pt.json')
  if not p.exists():continue
  q=metrics(p)
  row=dict(mesh=m,case=c)
  for k in ('all_MiB','peak_MiB','wall_s'):
   a=float(r['ext_'+k]);b=q[k]
   row['saved_'+k]=a;row['repeat_'+k]=b;row['change_'+k]=100*(b/a-1)
  print(m,c,*(round(row['change_'+k],3) for k in ('all_MiB','peak_MiB','wall_s')))
  rows.append(row)
 for k in ('all_MiB','peak_MiB','wall_s'):
  print(k,'median absolute change',st.median(abs(r['change_'+k]) for r in rows))
 if final:
  assert len(rows)==12
  write('reference_repeat.csv',rows)
if __name__=='__main__':run('final' in sys.argv)
