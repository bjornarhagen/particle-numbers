"""Exact support, ambiguity and Fourier tests for study 252."""
import csv
from collections import defaultdict
from itertools import combinations, product
from math import gcd


def threshold(d, reach):
    return max(2*d+1, 4*d-2*reach+1)


def gaps(sites, m):
    return [b-a-1 for a, b in zip(sites, sites[1:]+(sites[0]+m,))]


def supports(d, reach, m):
    totals = dict(supports=0, disconnected=0, sufficient=0, unresolved=0)
    for size in range(max(1, m-2*d), m+1):
        for sites in combinations(range(m), size):
            spaces = gaps(sites, m)
            split = sum(k>=reach for k in spaces)>1
            strong = m+sum(max(0, k-1) for k in spaces)>4*d-2
            totals["supports"] += 1
            totals["disconnected"] += split
            totals["sufficient"] += strong
            totals["unresolved"] += split and not strong
    t = threshold(d, reach)
    if m==t:
        assert not totals["unresolved"]
    elif reach<d:
        assert totals["unresolved"]
    count_test = ""
    if d in (3, 4) and reach==1 and m==t:
        count_test = int(20*totals["disconnected"]>19*totals["supports"])
    example = ""
    if (d, reach, m)==(2, 1, 7):
        example = sum(k>=reach for k in gaps((1,3,4,5,6), 7))
    return dict(d=d, reach=reach, T=t, M=m, **totals,
                over95=count_test, example_components=example)


def witness(d, case, reach, m, p, q, pairs=0, separating=0, circles=1):
    assert not p & q
    return dict(d=d, case=case, reach=reach, M=m, circles=circles,
                only_P=len(p), only_Q=len(q), neither=m-len(p|q),
                pairs=pairs, separating=separating)


def pair_witness(d, reach, m):
    sites = set(range(m))
    if m<=2*d:
        p_roots = list(range(m))+[0]*(2*d-m)
        q_roots = []
    else:
        a = m-2*d
        p_roots = list(sites-set(range(a)))
        q_roots = list(sites-set(range(a+reach, 2*a+reach)))
    assert len(p_roots)==2*d and (m<=2*d or len(q_roots)==2*d)
    p, q = sites-set(p_roots), sites-set(q_roots)
    assert not p & q and q and (p or m<=2*d)
    # Divide out the real nonzero factors at active sites. The only
    # changing term is Im(conj(f_j) f_k), proportional to det.
    pairs = separating = 0
    for j, k in combinations(range(m), 2):
        det = (j in p)*(k in q)-(k in p)*(j in q)
        distance = min(k-j, m+j-k)
        if distance<=reach:
            pairs += 1
            assert not det
        if distance==reach+1:
            separating += abs(det)
    assert (separating>0)==(m>2*d)
    return witness(d, "pairs", reach, m, p, q, pairs, separating)


def current_witness(d, m):
    inside = list(range(1, (m+1)//2))
    a, b = inside[:d], inside[d:]
    assert len(a)<=d and len(b)<d
    p = {j for j in range(m) if min(j,m-j) not in a}
    q = {j for j in range(m) if (2*j)%m and min(j,m-j) not in b}
    assert p|q==set(range(m))
    # After removing real nonzero factors, f=1 and g=+1 or -1.
    # For real values the quarter-turn reading is the sum of squares.
    pairs = 0
    for j, k in combinations(range(m), 2):
        s, t = (1 if h in p else -1 for h in (j,k))
        assert s*s+t*t==2
        pairs += 1
    return witness(d, "current", "", m, p, q, pairs)


def global_witness(d):
    aux = [(1,0,0)]+[(0,1,-r) for r in range(1,2*d)]
    for j in range(1, 2*d+2):
        p, q = set(), set()
        for i,(a,b,c) in enumerate(aux):
            v = j*c-j*j*b, j*j*a-c, b-j*a
            t = gcd(*v)
            assert t and v[0]+j*v[1]+j*j*v[2]==0
            x,y,z = (s//t for s in v)
            zeros = [k for k,(u,v,w) in enumerate(aux) if u*x+v*y+w*z==0]
            assert zeros==[i]
            active = q if i<d else p
            active.update([(x,y,z),(-x,-y,-z)])
        assert len(p|q)==4*d
    return witness(d, "global", "", 4*d, p, q, circles=2*d+1)


def readings():
    groups = [defaultdict(set) for _ in range(3)]
    for a,b,c,e in product(range(-2,3), repeat=4):
        i, j = a*a+b*b, c*c+e*e
        u, v = (a+c)**2+(b+e)**2, (a-e)**2+(b+c)**2
        real, imag = a*c+b*e, a*e-b*c
        assert (u-i-j, v-i-j)==(2*real, -2*imag)
        for group, key in zip(groups, ((i,j,u), (i,j,v), (i,j,u,v))):
            group[key].add((real, imag))
    counts = [sum(len(x)>1 for x in g.values()) for g in groups]
    assert counts[0] and counts[1] and not counts[2]
    return dict(in_phase=counts[0], quarter_turn=counts[1], both=counts[2])


def controls(d, collisions):
    w, intensity, current = defaultdict(int), defaultdict(int), defaultdict(int)
    for m,k in product(range(-d, d+1), repeat=2):
        a,b = m+d+1,k+d+1
        w[m+k,k] += a-b
        intensity[m-k] += a*b
        current[m-k] += (m+k)*a*b
    for s in (-1, 1):
        assert not any(v for (t,k),v in w.items() if t==s*2*d)
        assert not current[s*2*d] and intensity[s*2*d]
        assert current[s*(2*d-1)]
        assert any(v for (t,k),v in w.items() if t==s*(2*d-1))
    return dict(d=d, W_terms=sum(bool(v) for v in w.values()),
                I_edge=intensity[2*d], twice_J_next=current[2*d-1], **collisions)


def save(name, rows):
    with open(name+".csv", "w", newline="") as file:
        writer = csv.DictWriter(file, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    counts, examples = [], []
    for d in range(1, 9):
        for reach in range(1, d+2):
            t = threshold(d, reach)
            if d<=4:
                counts.extend(supports(d, reach, m) for m in (t-1,t))
            examples.extend(pair_witness(d, reach, m) for m in range(1,t))
        examples.extend(current_witness(d, m) for m in range(1,4*d+1))
        examples.append(global_witness(d))
    collisions = readings()
    save("thresholds", counts)
    save("witnesses", examples)
    save("controls", [controls(d, collisions) for d in range(1,9)])
