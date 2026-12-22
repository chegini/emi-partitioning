# SPDX-License-Identifier: Apache-2.0
"""Preserve an unsuccessful multistart map and record its single-start replacement."""
from pathlib import Path
import argparse
import shutil
from select_maps import DATA, read, geometry, write

def replace(dest, mesh, start, reason):
    name = (DATA/mesh/'name').read_text().strip()+'.part'
    source = start / name
    old = dest/'revised'/name
    failed = dest/'failed'/mesh
    record = dict(x.split('=') for x in (start/(mesh+'.txt')).read_text().split())
    candidate = geometry(mesh,source)
    if int(record['starts'])!=1 or int(record['halo'])!=candidate['halo'] or int(record['max_tets'])!=candidate['max_tets']:
        raise ValueError('single-start statistics mismatch')
    logs = read(dest/'generation.csv')
    maps = read(dest/'geometry.csv')
    idx, = [i for i,r in enumerate(logs) if r['mesh']==mesh]
    j, = [i for i,r in enumerate(maps) if r['mesh']==mesh and r['method']=='revised']
    if old.read_bytes()==source.read_bytes() or int(logs[idx]['starts'])<2:
        raise ValueError('no alternative start')
    failed.mkdir(parents=True)
    shutil.copyfile(old,failed/name)
    write(failed/'generation.csv',[logs[idx]])
    write(failed/'geometry.csv',[maps[j]])
    (failed/'reason.txt').write_text(reason+'\n')
    record.setdefault('starts','1')
    record.setdefault('winner','0')
    logs[idx]=dict(mesh=mesh,**record)
    maps[j]=dict(**candidate,method='revised')
    for key,rows in [('generation',logs),('geometry',maps)]:
        path=dest/(key+'.tmp')
        write(path,rows)
        path.replace(dest/(key+'.csv'))
    shutil.copyfile(source,old)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dest',type=Path)
    p.add_argument('mesh')
    p.add_argument('start',type=Path)
    p.add_argument('reason')
    a=p.parse_args()
    replace(a.dest,a.mesh,a.start,a.reason)
