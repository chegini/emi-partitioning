# SPDX-License-Identifier: Apache-2.0
"""Count membrane faces intersecting the rising AA window for every tag."""
import csv
import numpy as np


def rising(v):
    return (v[1:] > v[:-1]) & (v[:-1] <= -30) & (v[1:] >= -50)


def save_pilot(fields, stem, target):
    tags=fields.keys[fields.mem,0].astype(int)
    ids, inverse, counts=np.unique(tags,return_inverse=True,return_counts=True)
    intra=np.loadtxt(stem.with_suffix(".intra"),skiprows=1,dtype=int,ndmin=1)
    if not set(ids).issubset(set(intra)) or not np.array_equal(fields.keys[fields.mem,0],tags):
        raise ValueError("unexpected membrane tag")
    print("Membrane tags:",len(ids),flush=True)
    crossings=rising(fields.v)
    values=[np.bincount(inverse.ravel(),weights=m,minlength=len(ids)).astype(int) for m in crossings]
    with target.open('x',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['tag','faces']+[f'rising_{j+1}' for j in range(len(values))])
        writer.writerows(zip(ids,counts,*values))
