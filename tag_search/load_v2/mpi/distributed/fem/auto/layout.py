# SPDX-License-Identifier: Apache-2.0
"""Collect solver-owned vector lengths and macOS high-water RSS per rank."""
import csv


def collect_layout(folder,destination,steps=2):
    rss=[]
    with (destination/'layout.csv').open('x',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['rank','rss_bytes','initial',*[f'step{i+1}' for i in range(steps)]])
        for rank in range(10):
            value=int((folder/f'rss-{rank}.csv').read_text())
            with (folder/f'rows-{rank}.csv').open() as f:
                rows=[tuple(map(int,row)) for row in csv.reader(f)]
            if value<=0 or [i for i,n in rows]!=list(range(1,steps+2)) or min(n for i,n in rows)<=0:
                raise ValueError(f'bad solver layout on rank {rank}')
            rss.append(value)
            writer.writerow([rank,value,*(n for i,n in rows)])
    return rss
