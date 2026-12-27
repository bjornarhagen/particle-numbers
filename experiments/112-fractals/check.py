"""Independent full words, periodic trajectories and modular Pascal rows."""

from collections import Counter
import csv
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
FULL_RINGS = {*range(1,13),15,16,17,31,32,33,63,64}


def read(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))


@cache
def gate_table(m):
    return np.array([(a*c if b else c+m-a)%m
                     for a,b,c in product(range(m),repeat=3)],dtype=np.uint8)


def step(table,m,row):
    return table[(row[:,:-2]*m+row[:,1:-1])*m+row[:,2:]]


def upper(r,h,moved):
    # Full interior in coordinates centered on the middle vacancy.
    z = [int(x < -2*h or x%2) for x in range(-2*r,2*r+1)]
    if moved:
        z[2*r-2*h-2],z[2*r-2*h] = 0,1
    return z


def direct(m,r):
    """Shrink every actual word using a table, with no moving coordinates."""
    p = 2*r+1
    table = gate_table(m)
    choices = [(h,j) for h in range(r) for j in range(1+int(h!=0))]
    interiors = [[int(x<0 and x%2==0) for x in range(-2*r,2*r+1)]]
    interiors.extend(upper(r,h,j) for h,j in choices)
    row = np.array([[a,*interior,c] for interior in interiors
                    for a,c in ((1,1),(1,0),(0,1),(0,0))],dtype=np.uint8)
    for _ in range(p):
        row = step(table,m,row)
    output = row.reshape(-1,4)
    signed = np.array([1,-1,-1,1])
    vectors = np.stack([(output==v)@signed for v in range(m)],axis=1)
    assert not np.any(vectors[0])
    return {key:tuple(vector-vectors[0]) for key,vector in zip(choices,vectors[1:],strict=True)}


def pascal():
    rows = [[1]]
    for _ in range(256):
        previous = rows[-1]
        rows.append([u+v for u,v in zip([0]+previous,previous+[0],strict=True)])
    return rows


def digit_test(rows,n,k,m):
    if k<0 or k>n:
        return 0
    ans = 1
    while k:
        n,a = divmod(n,m)
        k,b = divmod(k,m)
        if b>a:
            return 0
        ans *= rows[a][b]
    return ans%m


def hist(m,residue,k):
    alpha = (-1)**k
    a = (alpha*residue)%m
    vec = [0]*m
    for i in (a,a-alpha-1):
        vec[i%m] += 1
    for i in (a-1,a-alpha):
        vec[i%m] -= 1
    return tuple(vec)


def check_cells():
    rows = read("cells.csv")
    index = {tuple(int(row[k]) for k in ("states","r","h","moved")):row for row in rows}
    assert len(index)==len(rows)==4*127**2
    triangle = pascal()
    for m in range(2,6):
        for r in range(1,128):
            for (h,moved),v in direct(m,r).items():
                row = index[m,r,h,moved]
                k = r+1+h
                residue = triangle[2*r][k]
                next_value = triangle[2*r+2][k+1]
                expected = (next_value-2*residue if moved else residue)%m
                digit = sum(digit_test(triangle,2*r,u,m)
                            for u in ((k-1,k+1) if moved else (k,)))%m
                assert int(row["digits"])==digit
                if m!=4:
                    assert digit==expected
                if not moved and m==4:
                    carries = k.bit_count()+(2*r-k).bit_count()-(2*r).bit_count()
                    assert (carries<=1)==(expected!=0)
                assert v==tuple(map(int,row["delta"].split()))==hist(m,expected,k+moved)
                assert int(row["residue"])==int(row["predicted"])==expected
                assert int(row["next_row"])==next_value%m
                if moved and m==2:
                    assert next_value%2==expected
    assert int(index[4,6,3,0]["digits"])==0 and int(index[4,6,3,0]["residue"])==2
    return index


def check_totals(index,details):
    totals = read("totals.csv")
    assert len(totals)==24
    by_limit = {(int(t["states"]),int(t["limit"])):t for t in totals}
    for m in (2,3,4,5):
        limits = {127:""}
        for j in range(1,8):
            cap = 2**j-1 if m in (2,4) else m**j//2
            if cap<=127:
                limits[cap] = str(j)
        for cap,level in limits.items():
            t = by_limit[m,cap]
            assert t["j"]==level
            nonzero,misses,changed,same,internal,internal_same = (0,)*6
            for r in range(1,cap+1):
                for h in range(r):
                    row = index[m,r,h,0]
                    nonzero += int(row["residue"])!=0
                    misses += row["digits"]!=row["residue"]
                    if h:
                        moved = index[m,r,h,1]
                        changed += row["residue"]!=moved["residue"]
                        same += moved["next_row"]==moved["residue"]
                        if r<127:
                            internal += 1
                            internal_same += index[m,r+1,h,0]["residue"]==moved["residue"]
            assert tuple(int(t[key]) for key in ("cells","nonzero","digit_misses","moved","changed",
                       "next_equal","next_measured","next_agree_measured"))==(
                cap*(cap+1)//2,nonzero,misses,cap*(cap-1)//2,changed,same,internal,internal_same)
            if level:
                j = int(level)
                if m==2:
                    predicted = (3**j-1)//2
                elif m==4:
                    predicted = ((j+11)*3**j//9-j-1)//2
                else:
                    half = (m+1)//2
                    predicted = half**j*(m**j-1)//4
                assert int(t["predicted"])==predicted==nonzero
            else:
                assert t["predicted"]==""
            if cap==127:
                assert (same==cap*(cap-1)//2)==(m==2)
                if details:
                    print("States, nonzero, digit misses, moved changes, next row matches",
                          m,nonzero,misses,changed,same)


@cache
def marks(r,h,moved):
    p = 2*r+1
    occupied = set(range(1,p)) - set(range(p-2*h,p,2))
    if moved:
        occupied.remove(p-2*h-2)
        occupied.add(p-2*h)
    occupied.update(range(p+1,2*p,2))
    X,Y = ({0,2*p,4*p} | {(i+shift+block*3*p)%(9*p)
                          for i in occupied for block in range(3)} for shift in (0,p))
    assert Counter((a-b)%(9*p) for a in X for b in X)==Counter((a-b)%(9*p) for a in Y for b in Y)
    assert len(X)==len(Y)==3+3*(p-1-h+r)
    return X,Y


def check_rings(cells):
    rows = read("rings.csv")
    expected = {(m,r,h,t) for r in FULL_RINGS for h in {0,(r-1)//2,r-1}
                for m in range(2,6) for t in range(1+(h>0))}
    for trial in rows:
        key = tuple(int(trial[k]) for k in ("states","r","h","moved"))
        expected.remove(key)
        m,r,h,j = key
        p = 2*r+1
        assert (int(trial["slots"]),int(trial["first"]))==(9*p,p)
        assert not int(trial["pair_error"]) and not int(trial["before"])
        X,Y = marks(r,h,j)
        assert int(trial["marks"])==len(X)
        states = np.array([[i in mask for i in range(9*p)] for mask in (X,Y)],dtype=np.uint8)
        table = gate_table(m)
        for _ in range(p):
            assert all(np.count_nonzero(states[0]==i)==np.count_nonzero(states[1]==i) for i in range(m))
            states = step(table,m,np.concatenate([states[:,-1:],states,states[:,:1]],axis=1))
        delta = tuple(np.count_nonzero(states[0]==i)-np.count_nonzero(states[1]==i) for i in range(m))
        assert any(delta) and delta==tuple(map(int,trial["delta"].split()))
        assert trial["delta"]==cells[key]["delta"]
    assert not expected
    return len(rows)


def check(details=False):
    cells = check_cells()
    check_totals(cells,details)
    rings = check_rings(cells)
    print(f"112  Verified {len(cells):,} local cells, 24 summaries and {rings} periodic pairs.")


if __name__=="__main__":
    import sys
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    check("--details" in sys.argv)
