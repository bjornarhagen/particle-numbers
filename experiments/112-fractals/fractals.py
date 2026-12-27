"""Recover an entry of Pascal's triangle from two population histograms."""

import csv
from math import comb
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
MAX_R = 127
FULL_RINGS = (*range(1,13),15,16,17,31,32,33,63,64)


def gate(m,a,b,c):
    return np.where(b==0,c-a,a*c) % m


def interactions(m,design,limit=MAX_R):
    """One background evolution for all translates of an interior.

    Track the two possible incoming values at each end of the shrinking word.
    None of the other sites in the remaining word can depend on those values.
    """
    cases = [(r,h) for r in range(1,limit+1)
             for h in (range(int(design=="moved"),r) if design!="lower" else [0])]
    if not cases:
        return {}
    p = np.array([2*r+1 for r,h in cases])
    centers = np.array([2*h for r,h in cases])
    origin = 2*(2*limit+1)
    x = np.arange(-origin,origin+1)
    if design=="lower":
        background = ((x<0) & (x%2==0)).astype(np.int16)
    else:
        background = ((x<0) | (x%2!=0)).astype(np.int16)
        if design=="moved":
            background[origin-2],background[origin] = 0,1
    left = np.tile(np.array([0,1],np.int16),(len(cases),1))
    right = left.copy()
    ans = {}
    first = 0
    for t in range(2*limit+1):
        stop = int(np.searchsorted(p,t+1,side="right"))
        if stop>first:
            middle = background[origin + centers[first:stop]]
            output = gate(m,left[:stop-first,:,None],middle[:,None,None],
                          right[:stop-first,None,:])
            for case,values in zip(cases[first:stop],output,strict=True):
                vector = [0]*m
                for state,sign in zip(values.flat,(1,-1,-1,1),strict=True):
                    vector[state] += sign
                ans[case] = tuple(vector)
            left,right = left[stop-first:],right[stop-first:]
            first = stop
        if first==len(cases):
            break
        mid = origin+centers[first:]
        a = mid-p[first:]+t+1
        b = mid+p[first:]-t-1
        left = gate(m,left,background[a,None],background[a+1,None])
        right = gate(m,background[b-1,None],background[b,None],right)
        background = gate(m,background[:-2],background[1:-1],background[2:])
        origin -= 1
    return ans


def decode(vector):
    m = len(vector)
    if 2 in vector:
        return (-vector.index(2)) % m
    if -2 in vector:
        return (vector.index(-2)+1) % m
    return -1


def digit_product(n,u,m):
    if not 0<=u<=n:
        return 0
    v = 1
    while n:
        v *= comb(n%m,u%m)
        n,u = n//m,u//m
    return v % m


def entries(m):
    lower = interactions(m,"lower")
    rows = []
    for moved in (0,1):
        upper = interactions(m,"moved" if moved else "original")
        for (r,h),a in upper.items():
            v = tuple(i-j for i,j in zip(a,lower[r,0],strict=True))
            n,u = 2*r,r-1-h
            indices = (u-1,u+1) if moved else (u,)
            predicted = sum(comb(n,i) for i in indices if i>=0) % m
            naive = sum(digit_product(n,i,m) for i in indices) % m
            rows.append((m,r,h,moved," ".join(map(str,v)),decode(v),predicted,
                         naive,comb(n+2,u+1)%m))
    return rows


def theory(m,j):
    if m==2:
        return (3**j-1)//2
    if m==4:
        if j==1:
            return 1
        return (3**j+3**(j-1)+(j-1)*3**(j-2)-j-1)//2
    return ((m*(m+1)//2)**j-((m+1)//2)**j)//4


def totals(m,rows):
    base = {(r,h):v for _,r,h,moved,_,v,_,_,_ in rows if not moved}
    limits = [(j,(2**j-1) if m%2==0 else (m**j-1)//2)
              for j in range(1,{2:7,3:5,4:7,5:3}[m]+1)]
    if limits[-1][1]<MAX_R:
        limits.append(("",MAX_R))
    for j,limit in limits:
        normal = [row for row in rows if row[1]<=limit and not row[3]]
        perturbed = [row for row in rows if row[1]<=limit and row[3]]
        internal = [row for row in perturbed if row[1]<MAX_R]
        yield (m,j,limit,len(normal),sum(row[5]!=0 for row in normal),
               theory(m,j) if j else "",sum(row[5]!=row[7] for row in normal),
               len(perturbed),sum(row[5]!=base[row[1],row[2]] for row in perturbed),
               sum(row[5]==row[8] for row in perturbed),len(internal),
               sum(row[5]==base[row[1]+1,row[2]] for row in internal))


def masks(r,h,moved):
    p = 2*r+1
    blocks = np.zeros(3*p,dtype=np.int16)
    blocks[1:p] = 1
    blocks[p-2*h:p:2] = 0
    if moved:
        blocks[p-2*h-2],blocks[p-2*h] = 0,1
    blocks[p+1:2*p:2] = 1
    x = np.tile(blocks,3)
    y = np.roll(x,p)
    x[[0,2*p,4*p]] = y[[0,2*p,4*p]] = 1
    return np.stack([x,y])


def pairs(bits):
    n = len(bits)
    w = sum(1 << int(i) for i in np.flatnonzero(bits))
    doubled = w | (w<<n)
    return [(w & (doubled>>k)).bit_count() for k in range(n)]


def rings(m):
    for r in FULL_RINGS:
        p = 2*r+1
        for h in sorted({0,(r-1)//2,r-1}):
            for moved in range(1+int(h>0)):
                row = masks(r,h,moved)
                count = int(row[0].sum())
                error = max(abs(x-y) for x,y in zip(*map(pairs,row),strict=True))
                before,first = 0,-1
                for t in range(p+1):
                    delta = np.bincount(row[0],minlength=m)-np.bincount(row[1],minlength=m)
                    if first<0 and np.any(delta):
                        first = t
                    if t<p:
                        before = max(before,int(np.abs(delta).max()))
                        row = gate(m,np.roll(row,1,axis=1),row,np.roll(row,-1,axis=1))
                yield m,r,h,moved,9*p,count,error,before,first," ".join(map(str,delta))


def write(name,header,rows):
    with (HERE/name).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    cell_rows,summary,full = [],[],[]
    for m in range(2,6):
        rows = entries(m)
        cell_rows.extend(rows)
        summary.extend(totals(m,rows))
        full.extend(rings(m))
    write("cells.csv","states r h moved delta residue predicted digits next_row",cell_rows)
    write("totals.csv","states j limit cells nonzero predicted digit_misses moved changed "
          "next_equal next_measured next_agree_measured",summary)
    write("rings.csv","states r h moved slots marks pair_error before first delta",full)
    print(f"112  Measured {len(cell_rows):,} cells, {len(summary)} totals and {len(full)} ring pairs.")


if __name__=="__main__":
    run()
