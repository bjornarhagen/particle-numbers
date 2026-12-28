"""Independent tick sweep for the signed six-view proposal. Python 3.10+, offline."""
from collections import Counter
from functools import lru_cache
from itertools import product
from typing import NamedTuple

LABELS = (-2, 1, 2, 3)
ALL = tuple(product(LABELS, repeat=2))
SIX = ((2,-2), (-2,2), (2,2), (2,3), (3,2), (1,1))
PORTS = [s for n in range(5) for s in product((-1,1), repeat=n)]
MUTANTS = ("without guides", "always right front", "strict > 6", "integer ticks",
           "include endpoint", "keep first per time and site")

def check(ok, message):
    if not ok:
        raise AssertionError(message)

class Track(NamedTuple):
    item: int
    side: int
    label: int
    z: int
    direction: int
    start: int  # eighths of a site

class Hit(NamedTuple):
    tick: int  # eighths of a tick
    site: int  # integer writer cell
    sign: int
    right: int
    height: int
    guides: bool

@lru_cache(None)
def install(port, offset):
    tracks = []
    for i, s in enumerate((1,) + port, -1):
        center = 0 if i == -1 or not offset else (7*i + offset) % 16
        for e, d in ((-1,s), (1,-s)):
            for x in LABELS:
                z = e if i == -1 else 2*x+e
                tracks.append(Track(i,e,x,z,d,(8*center+d*x) % 128))
    return tracks

@lru_cache(None)
def walk(start, step):
    # Walk the ring, with no equation for the meeting time.
    p, visits = start, []
    for tick in range(128):
        visits.append((p,tick))
        p = (p+step) % 128
    check(p == start and len(set(p for p,_ in visits)) == 128, "incomplete walk")
    return visits

def movie(left, right):
    # One sweep with all labels present. Keep repeated occurrences even at one site.
    cells = [[] for _ in range(128)]
    for r in right:
        cells[r.start].append(r)
    channels = {q: [] for q in ALL}
    encounters = 0
    for l in left:
        for p,t in walk(l.start, l.direction):
            for r in cells[p]:
                encounters += 1
                z = l.z+r.z
                if z <= 5:
                    continue
                sign = r.direction if l.direction == 1 else -r.direction
                channels[l.label,r.label].append(
                    Hit(t, p//8, sign, r.direction, z, l.item == -1 or r.item == -1))
    check(encounters == len(left)*len(right), "encounter multiplicity")
    return channels, encounters

def expected(a, b):
    # Independent hand table in row-major order of LABELS x LABELS.
    return (0, 0, b, -b,
            0, a*b, b-a*b, -b,
            a, a-a*b, a+b, a-b,
            -a, -a, b-a, -a-b)

def raw_volume(n, m, x, y):
    def weight(u):
        return 0 if u < 2 else 1 if u == 2 else 3 if u == 3 else 4
    return n*weight(x) + m*weight(y) + n*m*weight(x+y)

def wrong(hits):
    seen = {}
    for h in hits:
        seen.setdefault((h.tick,h.site), h.sign)
    return (sum(h.sign for h in hits if not h.guides),
            sum(h.right for h in hits),
            sum(h.sign for h in hits if h.height > 6),
            sum(h.sign for h in hits if h.tick % 8 == 0),
            sum(h.sign for h in hits) + sum(h.sign for h in hits if h.tick == 0),
            sum(seen.values()))

def trace(A, B, x, y):
    rows, _ = movie(install(A,0), install(B,0))
    hits = rows[x,y]
    print(f"A={A} B={B} Q={(x,y)} (tick/8, cell, sign) =",
          [(h.tick,h.site,h.sign) for h in hits], "total", sum(h.sign for h in hits))

def main():
    print("All port lengths 0..4, including empty, mixed and repeated signs")
    check(len(PORTS) == 31, "port count")
    layouts = ((0,0),(2,5))
    counters = Counter()
    wrong_counts = {q: Counter() for q in SIX}
    changed = 0
    for A, B in product(PORTS, repeat=2):
        a, b = sum(A), sum(B)
        before = {}
        for layout, (l,r) in enumerate(layouts):
            rows, count = movie(install(A,l), install(B,r))
            counters["movies"] += 1
            counters["encounters across 16 channels before filter"] += count
            n, m = len(A), len(B)
            check(sum(len(v) for v in rows.values()) == 16*n + 16*m + 31*n*m,
                  "pooled volume")
            check(sum(h.sign for v in rows.values() for h in v) == -a*b,
                  "pooled balance")
            counters["pooled checks"] += 1
            for q, answer in zip(ALL, expected(a,b), strict=True):
                hits = rows[q]
                score = sum(h.sign for h in hits)
                check(score == answer, (A,B,layout,q,score,answer))
                check(len(hits) == raw_volume(len(A),len(B),*q), ("volume",A,B,q))
                counters["all views checked"] += 1
                counters["records across 16 channels"] += len(hits)
                if q not in SIX:
                    continue
                counters["six target views checked"] += 1
                counters["records across six channels"] += len(hits)
                stamp = Counter((h.tick,h.site,h.sign) for h in hits)
                if not layout:
                    before[q] = stamp
                elif before[q] != stamp:
                    changed += 1
                if len({h.tick for h in hits}) < len(hits):
                    counters["target views with simultaneous hits"] += 1
                for name, trial in zip(MUTANTS, wrong(hits), strict=True):
                    if trial != answer:
                        wrong_counts[q][name] += 1
    for name, value in counters.items():
        print(name, value)
    print("changed multisets of (time,cell,sign) between layouts", changed,
          "of", len(PORTS)**2*len(SIX))
    print("Mutant wrong totals by query, then combined, among target views")
    print(*SIX)
    for name in MUTANTS:
        counts = [wrong_counts[q][name] for q in SIX]
        check(sum(counts) > 0, ("surviving mutant",name))
        print(name, counts, sum(counts))
    # Exploratory search. Success here would be a counterexample to recovery.
    keys = {}
    for A, B in product(PORTS, repeat=2):
        rows, _ = movie(install(A,0), install(B,0))
        key = tuple(sorted((h.tick,h.site,h.sign) for v in rows.values() for h in v))
        if key in keys and keys[key] != (sum(A),sum(B)):
            print("pooled time,cell,sign alias", keys[key], (sum(A),sum(B)))
            break
        keys[key] = (sum(A),sum(B))
    else:
        print("No different input totals shared the full unlabelled time,cell,sign multiset",
              "in 961 zero-center cases. Finite search only.")
    print("All centers zero")
    trace((1,),(1,),1,1)
    trace((1,),(-1,),1,1)
    trace((1,1),(1,),1,1)
    trace((1,-1),(1,),1,1)
    trace((),(1,),1,1)
    rows, _ = movie(install((1,-1,1),0), install((-1,-1),0))
    print("A=(1,-1,1), B=(-1,-1) (reading, volume) in query order",
          [(sum(h.sign for h in rows[q]),len(rows[q])) for q in SIX])
    print("PASS")

if __name__ == "__main__":
    main()
