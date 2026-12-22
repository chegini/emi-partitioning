# SPDX-License-Identifier: Apache-2.0
"""Validate a completed paired study and produce a self-contained results table."""
import argparse
import math
from pathlib import Path
from statistics import median

from select_maps import CASES, DATA, HERE, geometry, read, write

FIELDS = ('peak_MiB', 'seconds', 'payload_MiB')


def validate_maps():
    saved = read(HERE / 'geometry.csv')
    if len(saved) != 4*len(CASES):
        raise ValueError('incomplete map summary')
    refs = {row['mesh']: row for row in read(DATA / 'restarts.csv')}
    for mesh in CASES:
        name = (DATA/mesh/'name').read_text().strip()+'.part'
        for method in ('ptscotch', 'revised', 'p1', 'adaptive'):
            folder = HERE if method in ('ptscotch', 'revised') else HERE.parent / 'results'
            actual = geometry(mesh, folder/method/name)
            expected, = [r for r in saved if r['mesh']==mesh and r['method']==method]
            if any(expected[k] != str(v) for k,v in actual.items()):
                raise ValueError(f'wrong geometry for {mesh} {method}')
            if method == 'ptscotch' and actual['halo'] != int(refs[mesh]['best']):
                raise ValueError('PT-SCOTCH reference mismatch')


def summarize(rows, baseline):
    result = []
    for mesh in CASES:
        for mode in ('p1','adaptive'):
            block = [r for r in rows if r['mesh']==mesh and r['case']==mode]
            if not any(r['version']==baseline for r in block):
                continue
            versions = {r['version'] for r in block}
            reps = {int(r['repeat']) for r in block}
            if not {'ptscotch', 'revised'}.issubset(versions) or not versions <= {'ptscotch', 'revised', 'previous'}:
                raise ValueError('missing or unexpected partition')
            if len(reps)==len(versions):
                for v in versions:
                    if len({r['order'] for r in block if r['version']==v}) != len(versions):
                        raise ValueError('unbalanced launch order')
            if reps != set(range(1, max(reps)+1)):
                raise ValueError('missing repeat')
            for rep in reps:
                group = [r for r in block if int(r['repeat']) == rep]
                if (len(group)!=len(versions) or {r['version'] for r in group}!=versions
                    or sorted(int(r['order']) for r in group)!=list(range(1,len(versions)+1))):
                    raise ValueError('unmatched run order or duplicate observation')
            entry = dict(mesh=mesh, case=mode, repeats=len(reps), reference=baseline)
            for key in FIELDS:
                for v in (baseline, 'revised'):
                    numbers = [float(r[key]) for r in block if r['version']==v]
                    if any(not math.isfinite(x) or x<=0 for x in numbers):
                        raise ValueError('invalid metric')
                    label = 'reference' if v==baseline else 'revised'
                    entry[label+'_'+key] = median(numbers)
                entry['pct_'+key] = 100*(entry['revised_'+key]/entry['reference_'+key]-1)
            result.append(entry)
    return result


def display(results):
    names = {'p1': 'P1', 'adaptive': 'Adaptive P2'}
    units = {'peak_MiB':'MiB', 'seconds':'s', 'payload_MiB':'MiB'}

    def cell(value, row=None, key=None):
        colour = '#086656' if value < 0 else '#974020'
        values = ''
        if row:
            a = row['reference_'+key]
            b = row['revised_'+key]
            values = f'<small>{a:,.2f} → {b:,.2f} {units[key]}</small>'
        return f'<td style="color:{colour}">{value:+.2f}%{values}</td>'

    parts = ['<table><thead><tr><th>Mesh</th><th>Method</th><th>Runs per map</th>'
             '<th>Peak RSS</th><th>Wall time</th><th>PETSc payload</th></tr></thead><tbody>']
    for row in results:
        parts.append(f'<tr><td>{row["mesh"].upper()}</td><td>{names[row["case"]]}</td>'
                     f'<td>{row["repeats"]}</td>'+
                     ''.join(cell(row['pct_'+k],row,k) for k in FIELDS)+'</tr>')
    for key,subset in [('Repeated cases', [r for r in results if r['repeats']>1]),
                       ('Single-run cases', [r for r in results if r['repeats']==1]),
                       ('Excluding both fallback meshes',
                        [r for r in results if r['mesh'] not in ('gonzo','rmtest')]),
                       ('All cases',results)]:
        if not subset or (key!='All cases' and len(subset)==len(results)):
            continue
        med = [median(r['pct_'+k] for r in subset) for k in FIELDS]
        parts.append(f'<tr class="summary"><td colspan="3">{key} · median</td>'+
                     ''.join(cell(v) for v in med)+'</tr>')
        print(results[0]['reference'],key,len(subset),dict(zip(FIELDS,med)))
    return ''.join(parts)+'</tbody></table>'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('runs',type=Path,nargs='+')
    args = parser.parse_args()
    validate_maps()
    rows = [r for path in args.runs for r in read(path)]
    if not rows or len({r['revision'] for r in rows})!=1:
        raise ValueError('missing measurements or different solver revisions')
    for r in rows:
        if r['mesh'] not in CASES or r['case'] not in ('p1','adaptive'):
            raise ValueError('unexpected mesh or case')
        if not all(0<=float(r[key])<.001 for key in ('max_vm_diff_mV','max_disc_diff_mV')):
            raise ValueError('voltage check failed')
    for mesh in {r['mesh'] for r in rows}:
        for mode in ('p1','adaptive'):
            block = [r for r in rows if r['mesh']==mesh and r['case']==mode]
            if not {'revised','ptscotch'}.issubset({r['version'] for r in block}):
                raise ValueError('missing solver or control')
    dest = args.directory
    dest.mkdir(parents=True)
    write(dest/'runs.csv',rows)
    page = ['''<!doctype html><html lang="en"><meta charset="utf-8">
<title>EMI partition comparison</title><style>
body{font:16px/1.5 system-ui,sans-serif;max-width:980px;color:#143249;margin:3rem auto;padding:0 2rem}
h1{margin-bottom:0}h2{font-size:1.28rem;margin-top:2rem;color:#134e79}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}
th,td{text-align:right;border-bottom:1px solid #d6e0e5;padding:7px}
th:nth-child(-n+2),td:nth-child(-n+2){text-align:left}
small{display:none;color:#405768;font-weight:400;white-space:nowrap}body:has(#show:checked) small{display:block}
label{cursor:pointer;color:#134e79;font-weight:600}tr.summary,thead{background:#eaf1f4;font-weight:650}p{color:#3b5364}
@media print{body{margin:0;font-size:11px}table{break-inside:avoid}h2{break-after:avoid}}
</style><body><h1>EMI partition comparison</h1>
<p>openCARP · PETSc · 10 local MPI ranks · two steps of 10 µs · original meshes</p>
<p>Negative changes indicate reductions with the revised partition. Each row compares
medians for the same mesh and method. Each mesh and method has equal weight in the final row.
Three repetitions on RIZZO and ROBIN use rotated launch orders. Treat individual runs as preliminary.</p>
<p><strong>Validation exceptions.</strong> The 16-start GONZO map failed P1 convergence.
On RMTEST the 16-start P1 result exceeded the 0.001 mV voltage tolerance.
These attempts are excluded. Rows for these meshes use a single-start fallback.</p>
<label><input type="checkbox" id="show"> Show absolute measurements (reference → revised)</label>''']
    summaries=[]
    for b,title in [('ptscotch','Relative to Xavier’s PT-SCOTCH maps'),
                    ('previous','Relative to the previous distributed partitioner')]:
        comparisons = summarize(rows,b)
        if comparisons:
            write(dest/(b+'.csv'),comparisons)
            page.extend(['<h2>'+title+'</h2>',display(comparisons)])
            for name,subset in [('repeated', [r for r in comparisons if r['repeats']>1]),
                                ('single', [r for r in comparisons if r['repeats']==1]),
                                ('no_fallback', [r for r in comparisons if r['mesh'] not in ('gonzo','rmtest')]),
                                ('all',comparisons)]:
                if subset:
                    summaries.append(dict(reference=b, subset=name, cases=len(subset), **{
                        'median_pct_'+k:median(r['pct_'+k] for r in subset) for k in FIELDS}))
    write(dest/'summary.csv',summaries)
    page.append('''<p>Peak RSS is the largest resident memory peak across ranks. Wall time
includes launch, setup and output. Offline partition generation is excluded. Payload is
half the summed PETSc Main Stage message length. Adaptive P2 uses matrix-free quadratic
contributions. These short runs cannot establish sustained speedups or multi-node scaling.</p>''')
    page.append(f'<p>Solver revision {rows[0]["revision"][:9]} · {len(rows)} runs · '
                f'Largest membrane voltage difference from PT-SCOTCH '
                f'{max(float(r["max_vm_diff_mV"]) for r in rows):.3g} mV</p></body></html>')
    (dest/'comparison.html').write_text(''.join(page))


if __name__ == '__main__':
    main()
