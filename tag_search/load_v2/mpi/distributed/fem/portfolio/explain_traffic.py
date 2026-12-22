# SPDX-License-Identifier: Apache-2.0
"""Summarize nested PETSc events independently, using archived measurements from the PT-SCOTCH comparison."""
import csv
import io
import math
import statistics
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent / 'results'
EVENTS = ['summary','KSPSolve','PCApply','MatMult','VecScatterBegin','PCSetUp']


def collect():
    records = {}
    with zipfile.ZipFile(ROOT / 'profiles.zip') as archive, (ROOT / 'runs.csv').open() as stream:
        for row in csv.DictReader(stream):
            m, c, t, arm = (row[k] for k in ('mesh', 'case', 'repeat', 'version'))
            path = f'{m}-{c}-{t}/{m}/{c}/{arm}/petsc.csv'
            events = list(csv.DictReader(io.StringIO(archive.read(path).decode())))
            stats = dict(iterations=int(row['iterations']), halo=int(row['halo']))
            for name in EVENTS:
                group = [r for r in events if r['Event Name']==name]
                if sorted(int(r['Rank']) for r in group) != list(range(10)):
                    raise ValueError(f'Incomplete event {name} in {path}')
                stats[name] = sum(float(r['Message Length']) for r in group) / (2 * 1024**2)
            if not math.isclose(stats['summary'], float(row['payload_MiB'])):
                raise ValueError(f'Inconsistent payload in {path}')
            stats['KSP_per_iteration'] = stats['KSPSolve'] / stats['iterations']
            pair = records.setdefault((m,c,t), {})
            if arm in pair:
                raise ValueError(f'Duplicate {path}')
            pair[arm] = stats
    if len(records)!=24:
        raise ValueError('Expected 24 matched pairs')
    output = []
    for (m,c,t), pair in records.items():
        ref, chosen = pair['ptscotch'], pair['selected']
        result = dict(mesh=m, case=c, trial=t)
        for k in ref:
            unit = '' if k in ('iterations','halo') else '_MiB'
            result[k+'_PT'+unit] = ref[k]
            result[k+'_selected'+unit] = chosen[k]
            result[k+'_change_pct'] = 100*(chosen[k]/ref[k]-1)
        output.append(result)
    return output


if __name__ == '__main__':
    rows = collect()
    with (ROOT / 'event_comparison.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    cases = sorted({(x['mesh'],x['case']) for x in rows})
    for key in ['iterations','halo',*EVENTS,'KSP_per_iteration']:
        values = [statistics.median(r[key+'_change_pct'] for r in rows
                                   if (r['mesh'],r['case'])==case) for case in cases]
        print(key, 'lower in', sum(v<0 for v in values),'of',len(values),
              'cases, median change',round(statistics.median(values),2),'%')
