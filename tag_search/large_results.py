# SPDX-License-Identifier: Apache-2.0
"""Audit the two additional adaptive P2 comparisons directly from the rank logs."""
import csv, json, statistics, re
from pathlib import Path
from math import isclose

def read(path):
 with open(path) as f:return list(csv.DictReader(f))

def measure(mesh,mode):
 path=Path(mesh)/('log_aamf_'+mode)
 data=json.loads(path.with_suffix('.json').read_text())
 command=data['command']
 assert command[command.index('-n')+1]=='10'
 assert command[command.index('-phys_region[0].ptype')+1]=='7'
 assert command[command.index('-emip2_aa')+1]=='1'
 assert command[command.index('-p2_parab_pc')+1]=='1'
 assert '-emip2_aa_matrix_free true' in data['options']
 if mesh=='rmtest':assert command[command.index('-stim[0].elec.geomID')+1]=='139'
 log=path.with_suffix('.log').read_text()
 counts=re.findall(r'AA t=([0-9.]+) ms active_edges=(\d+)/(\d+)',log)
 assert len(counts)==3 and float(counts[1][0])==.01 and int(counts[1][1])>0
 rows=[r for r in read(path.with_suffix('.csv')) if r['Stage Name']=='Main Stage' and r['Event Name']=='summary']
 assert sorted(int(x['Rank']) for x in rows)==list(range(10))
 return sum(float(x['Message Length']) for x in rows)/2097152,counts[1],data['hash'],data['surface']
out=[]
for mesh,trial in [('animal',16),('rmtest',0)]:
 r=next(r for r in read('comparison_best.csv') if r['mesh']==mesh and r['case']=='aamf')
 assert int(r['trial'])==trial
 a,ac,ah,asurf=measure(mesh,'best' if trial else 'ext')
 b,bc,bh,bsurf=measure(mesh,'new')
 assert ah==bh and asurf==bsurf and ac[2]==bc[2]
 saved=100*(a-b)/a
 assert isclose(saved,-float(r['pct_all_MiB'])) and isclose(a,float(r['ext_all_MiB'])) and isclose(b,float(r['all_MiB']))
 z=dict(mesh=mesh,trial=trial,PT_SCOTCH_MiB=a,new_MiB=b,reduction_pct=saved,reference_active=int(ac[1]),new_active=int(bc[1]),total_edges=int(ac[2]),max_voltage_diff_mV=r['diff_mV'],max_disc_diff_mV=r['gap_mV'],wall_change_pct=r['pct_wall_s'],peak_change_pct=r['pct_peak_MiB'])
 out.append(z)
 print(z)
with open('large_results.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
