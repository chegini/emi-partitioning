# SPDX-License-Identifier: Apache-2.0
"""Check partition files and the paired measurements using only the standard library."""
import csv
from math import isclose
from pathlib import Path
from statistics import median
from zipfile import ZipFile


def rows(filename):
    with open(filename) as data:
        return list(csv.DictReader(data))


def integers(filename):
    return list(map(int, Path(filename).read_text().split()))


def check_map(mesh, archive, reference):
    source = Path('..') / mesh
    name = (source / 'name').read_text().strip()
    raw = list(map(int, archive.read(f'{mesh}/{name}.part').split()))
    tags = integers(source / 'tags')
    assignment = integers(mesh + '.assignment')
    assert set(assignment) == set(range(10))
    assert raw[0] == len(raw) - 1 == len(tags)
    assert raw[1::2] == tags[::2]
    assert raw[2::2] == [assignment[i] for i in tags[1::2]]
    graph = (source / 'graph').read_text().splitlines()
    n, total, edges = map(int, graph[0].split())
    assert len(assignment) == n and len(graph) == 1 + n + edges
    loads, faces = [0] * 10, [0] * 10
    surface = integers(mesh + '.surf')
    assert len(surface) == 2 * n
    for i, rank in enumerate(assignment):
        loads[rank] += int(graph[1 + i].split()[0])
        faces[rank] += surface[2 * i]
    copies = 0
    for line in graph[1 + n:]:
        size, count, *groups = map(int, line.split())
        assert len(groups) == size
        copies += count * (len({assignment[g] for g in groups}) - 1)
    target = next(r for r in rows('geometry_v2.csv') if r['mesh'] == mesh and r['map'] == 'v2')
    assert copies == int(target['copies']) < int(reference['best'])
    assert sum(loads) == total and max(loads) == int(target['peak_tets'])
    assert max(faces) == int(target['peak_faces'])


def main():
    references = rows('../restarts.csv')
    pairs = rows('paired_results.csv')
    expected = {(r['mesh'], case) for r in references for case in ('p1', 'aamf')}
    assert len(pairs) == len(expected) == 12
    assert {(r['mesh'], r['case']) for r in pairs} == expected
    with ZipFile('Maps_10r.zip') as archive:
        assert len(archive.namelist()) == 6 and archive.testzip() is None
        for ref in references:
            check_map(ref['mesh'], archive, ref)
    for row in rows('summary.csv'):
        key = row['measure']
        changes = [100 * (float(r['v2_' + key]) / float(r['pt_' + key]) - 1) for r in pairs]
        assert isclose(median(changes), float(row['paired_median_pct']))
        assert sum(x < 0 for x in changes) == int(row['lower'])
    print('Verified six maps and twelve paired measurements.')


if __name__ == '__main__':
    main()
