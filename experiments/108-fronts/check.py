"""Independent background dynamics, cycle certificates and truth-table updates."""

from collections import Counter, defaultdict
import csv
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))


def truth(rule):
    return tuple(int(v) for v in f"{rule:08b}"[::-1])


def shrink(bits,table):
    return [table[4*a+2*b+c] for a,b,c in zip(bits,bits[1:],bits[2:])]


def initial_loss(table,j):
    src = [int(x%2==0 and x<2*j) for x in range(-9,10)]
    rows = [[0,*src[1:-1],0],[1,*src[1:-1],0],[0,*src[1:-1],1]]
    left = right = 0
    for h in (1,2,3):
        rows = [shrink(row,table) for row in rows]
        if not left and rows[0][0]==rows[1][0]:
            left = h
        if not right and rows[0][-1]==rows[2][-1]:
            right = h
    return left,right


def classification():
    rows = read("classification.csv")
    groups = defaultdict(set)
    dual = {}
    for rule,row in zip(range(256),rows,strict=True):
        assert int(row["rule"])==rule
        table = truth(rule)
        partner = dual[rule] = int(row["dual"])
        assert 0<=partner<256
        assert truth(partner)==tuple(1-table[k] for k in (7,3,5,1,6,2,4,0))
        h0,h1 = [table[j]+table[j+5]-table[j+1]-table[j+4] for j in (0,2)]
        assert (h0,h1)==(int(row["H0"]),int(row["H1"]))
        losses = initial_loss(table,0)
        assert losses==initial_loss(table,1)==(int(row["left_lost"]),int(row["right_lost"]))
        kind = row["kind"]
        if h0==h1==0:
            assert kind=="gate"
        elif any(losses):
            assert kind=="path"
        else:
            assert kind in ("strip","fixed","affine","active")
        groups[kind].add(rule)
    assert groups["fixed"]=={6,14,113,134,142}
    assert groups["affine"]=={90,105,150,165}
    assert groups["active"]=={22,122,181,182,218,250}
    assert groups["strip"]=={30,62,73,82,97,98,106,114,121,158,166,210,234,242}
    for rule in groups["fixed"]:
        table = truth(rule)
        for code in (0,2,4,5):
            mid = (code//2)%2
            assert table[code]==(mid^(rule==113))
            if rule==113:
                assert table[7-code]==mid
        for j in (0,1):
            a,b,c = ((0^int(rule==113)),j^int(rule==113),(0^int(rule==113)))
            if j==0:
                assert table[2*a+b]==table[4+2*a+b]
            else:
                assert table[4*b+2*c]==table[4*b+2*c+1]
    return groups,dual


def verify_cycle(rule,j,rows):
    """Recreate each strip from a wide finite cone with no strip update law."""
    n = len(rows)
    assert n>0
    origin = 2*n+8
    sites = [int(x<2*j and not x%2) for x in range(-origin,origin+1)]
    states = []
    blocked = []
    gate = truth(rule)
    for t in range(n+1):
        a = tuple(sites[origin-2*t+k] for k in range(-2,8))
        b = tuple(sites[origin-k] for k in range(-2,8))
        if t==n:
            assert (a,b) in states
            start = states.index((a,b))
            assert int(rows[-1]["next"])==start
            break
        assert (a,b) not in states
        states.append((a,b))
        row = rows[t]
        assert int(row["t"])==t
        if t+1<n:
            assert int(row["next"])==t+1
        assert tuple(map(int,row["left"]))==a and tuple(map(int,row["right"]))==b
        def killed(x,y):
            return int(shrink([0,x,y],gate)==shrink([1,x,y],gate))
        def reverse_killed(x,y):
            return int(shrink([y,x,0],gate)==shrink([y,x,1],gate))
        left = tuple(killed(a[k],a[k+1]) for k in (2,4,6,8))
        right = tuple(reverse_killed(b[k],b[k+1]) for k in (2,4,6,8))
        assert left==tuple(map(int,row["blocked_left"]))
        assert right==tuple(map(int,row["blocked_right"]))
        blocked.append(tuple(x or y for x,y in zip(left,right)))
        sites = shrink(sites,gate)
    # From the first repeated state onward both autonomous strips repeat.
    period = n-start
    def index(t):
        return t if t<n else start+(t-start)%period
    for r in range(4,max(4,start)+period):
        assert any(blocked[index(r+i)][i] for i in range(4))
    return start,period


def cycles(group,details):
    cases = defaultdict(list)
    for row in read("cycles.csv"):
        cases[int(row["rule"]),int(row["j"])].append(row)
    assert set(cases)=={(rule,j) for rule in group for j in (0,1)}
    outcomes = [verify_cycle(rule,j,rows) for (rule,j),rows in cases.items()]
    if details:
        print("Strip transients and periods",Counter(outcomes))


def mux(x,u,v):
    return u^(x&(v^u))


def evaluate(p,rules):
    """Each byte carries the eight endpoint choices in reverse bit order.

    Use vectorized truth table lookups via three binary selection stages.
    The extra row tests the changed center for 146.
    """
    gates = [truth(rule) for rule in (*rules,146)]
    f = np.array(gates,dtype=np.uint8).T[:,:,None]*255
    sites = [0xf0] + [255 if i%2 and i<p else 0xcc if not i%2 else 0
                      for i in range(1,2*p)] + [0xaa]
    row = np.tile(np.array(sites,dtype=np.uint8),(len(gates),1))
    row[-1,p] = 255
    for _ in range(p):
        x,y,z = row[:,:-2],row[:,1:-1],row[:,2:]
        lo = mux(y,mux(z,f[0],f[1]),mux(z,f[2],f[3]))
        hi = mux(y,mux(z,f[4],f[5]),mux(z,f[6],f[7]))
        row = mux(x,lo,hi)
    return [truth(int(b)) for b in row[:,0]]


def interaction(values):
    return sum((-1 if k.bit_count()%2==0 else 1)*v for k,v in enumerate(values))


def predicted(rule,j,p):
    """Canonical interaction on B_j, derived before undoing reflection."""
    power_plus = p+1 in {2**k for k in range(1,16)}
    power_minus = p-1 in {2**k for k in range(1,16)}
    if rule==22:
        if (p//2-j)%2==0:
            return 0
        return 1 if not j and power_plus else -2
    if rule==122:
        return -2
    if rule==181:
        return 2
    if rule==182:
        return -2 if j and power_plus else 2
    if rule==218:
        return -1 if power_minus else -2
    if rule==250:
        return -1
    return 0


def trials(groups,dual,details):
    records = defaultdict(dict)
    for row in read("trials.csv"):
        p,rule = int(row["p"]),int(row["rule"])
        assert rule not in records[p]
        records[p][rule] = row
    all_radii = set(range(3,130,2)) | {137} | {2**k+j for k in range(8,13) for j in (-1,1)}
    assert set(records)==all_radii
    selected = groups["active"] | {dual[k] for k in groups["active"]} | {90,150}
    signs = defaultdict(list)
    for p,rows in records.items():
        rules = list(range(256)) if p<=1025 else sorted(selected)
        assert set(rows)==set(rules)
        result = evaluate(p,rules)
        assert interaction(result[-1])==-2
        count = 0
        for rule,u in zip(rules,result[:-1],strict=True):
            row = rows[rule]
            assert row["forced_center"]==("-2" if rule==146 else "")
            assert truth(int(row["outputs"]))==tuple(u[k] for k in (0,4,2,6,1,5,3,7))
            e0 = u[5]+u[0]-u[4]-u[1]
            e1 = u[7]+u[2]-u[6]-u[3]
            gap = interaction(u)
            assert (e0,e1,gap)==tuple(int(row[k]) for k in ("E0","E1","gap"))
            count += int(gap!=0)
            if p<9:
                assert row["predicted"]==""
            else:
                if rule in groups["affine"]:
                    assert gap==0
                else:
                    assert e0==predicted(rule,0,p)
                    assert e1==-predicted(dual[rule],1,p)
                assert gap==int(row["predicted"])
                if (rule==146 and gap==2) or (rule==218 and gap==1):
                    signs[rule].append(p)
        assert count=={3:30,5:15,7:12}.get(p,11)
    if details:
        print("Radii with 146 positive or 218 equal to one",dict(signs))
    return sum(map(len,records.values()))


def check(details=False):
    groups,dual = classification()
    cycles(groups["strip"],details)
    if details:
        print("Canonical rule classes",{k:len(v) for k,v in groups.items()})
    n = trials(groups,dual,details)
    print(f"108  Verified 256 rule classes, 28 strip cycles and {n:,} interactions.")


if __name__=="__main__":
    import sys
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    check("--details" in sys.argv)
