"""Verify annular forecasts, side crossings, and signs of the hidden roots."""
from collections import defaultdict
import csv
from itertools import combinations, product
from math import hypot, isfinite, pi
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
WINDOWS = {"A": (2,5.5,0,0), "B": (2,8,0,0), "C": (2,10,3,0),
           "D": (7,5.5,0,0), "E": (7,8,0,0), "F": (9,8.5,0,2.5)}
GRIDS = .125, .0625
VARIANTS = 0, 1, -1


def rows(file):
    with file.open() as f:
        yield from csv.DictReader(f)


def key(r):
    return r["window"], float(r["h"]), int(r["tick"])


def closest(a,b):
    # The altitude to a chord is its minimum radius only for an interior foot.
    dot = (a.conj()*b).real
    inside = (dot < abs(a)**2) & (dot < abs(b)**2)
    height = abs((a.conj()*b).imag)/np.maximum(abs(b-a), 1e-100)
    return np.where(inside, height, np.minimum(abs(a), abs(b))).min()


def angle(a,b):
    assert closest(a,b) > 1e-8
    return np.angle(b/a)/(2*pi)


def triangles(a,b,c,d):
    turns = np.r_[angle(a,b)+angle(b,c)+angle(c,a), angle(a,c)+angle(c,d)+angle(d,a)]
    assert abs(turns-np.rint(turns)).max() < 1e-10
    return int((turns > .5).sum()), int((turns < -.5).sum())


def strips():
    fields, balance = {}, {}
    for r in rows(HERE/"strips.csv"):
        label, h, tick = k = key(r)
        assert k not in fields
        z = np.fromstring(r["values"], sep=" ").view(complex)
        assert len(z)*h == 40 and np.isfinite(z).all()
        fields[k] = z
        neighbor = np.roll(z, -1)
        assert abs(float(r["edge"])-closest(z,neighbor)) < 1e-12
        total = angle(z, neighbor).sum()
        assert abs(total-int(r["ray"])) < 1e-10
        if tick:
            earlier = fields[label,h,tick-1]
            following = np.roll(earlier, -1)
            first = triangles(earlier,z,neighbor,following)
            second = triangles(z,neighbor,following,earlier)
            for plus, minus in (first, second):
                assert int(r["ray"]) == balance[label,h,tick-1]+plus-minus
        else:
            first = second = (0,0)
        assert (*first,*second) == tuple(int(r[f]) for f in "plus_ac minus_ac plus_bd minus_bd".split())
        assert int(r["forecast_ac"]) == int(r["forecast_bd"]) == int(r["ray"])
        balance[k] = int(r["ray"])
    assert set(balance) == {(label,h,t) for label,h in product(WINDOWS,GRIDS)
                            for t in range(round(2/h)+1)}
    return balance


def check_root(r):
    x, y, sign, x0, y0, width = (float(r[f]) for f in "x y sign x0 y0 width".split())
    h = float(r["h"])
    assert sign in (-1,1) and h/width in (1,2,4,8,16,32,64)
    assert -5 < x-.31*h < 5 and -5 < y-.17*h < 5
    s, t = (x-x0)/width, (y-y0)/width
    assert 0 < s < 1 and 0 < t < 1
    a,b,c,d = (complex(float(r[k+"r"]), float(r[k+"i"])) for k in "abcd")
    assert abs((1-t)*(a*(1-s)+b*s)+t*(d*(1-s)+c*s)) < 1e-10
    for dx, dy in product((b-a,c-d), (d-a,c-b)):
        assert sign*(dx.conjugate()*dy).imag > 1e-12*width**2
    for start, end in ((a,b),(b,c),(c,d),(d,a)):
        assert sign*(start.conjugate()*end).imag > 1e-12*width**2
    return x,y,sign


def read_roots():
    roots = defaultdict(list)
    for r in rows(HERE/"roots.csv"):
        k = (*key(r), int(r["variant"]))
        assert int(r["index"]) == len(roots[k])
        x,y,sign = check_root(r)
        assert all(hypot(x-a,y-b) > 1e-10 for a,b,_ in roots[k])
        roots[k].append((x,y,sign))
    return roots


def baseline(roots, frames):
    """Where available, recheck all unmodified cases against the earlier wide crop."""
    path = HERE.parent/"59-recheck"/"zeros.csv"
    if not path.is_file():
        return
    earlier = defaultdict(list)
    for r in rows(path):
        earlier[int(r["case"]),float(r["t"])].append(tuple(float(r[f]) for f in ("x","y","sign")))
    for label, h, t, v in frames:
        if v:
            continue
        case, time, dx, dy = WINDOWS[label]
        ref = earlier[case+(18 if h == .0625 else 0), time+t*h/2]
        expected = [(x-dx,y-dy,q) for x,y,q in ref if abs(x-dx-.31*h) < 5 and abs(y-dy-.17*h) < 5]
        actual = roots.get((label,h,t,v), [])
        assert len(expected) == len(actual)
        for x,y,q in expected:
            assert any(s == q and hypot(x-a,y-b) < 1e-8 for a,b,s in actual)


def main(details):
    balances, roots = strips(), read_roots()
    frames = {}
    errors = []
    for r in rows(HERE/"frames.csv"):
        label, h, tick = k = key(r)
        v = int(r["variant"])
        full = (*k,v)
        assert full not in frames
        assert float(r["time"]) == WINDOWS[label][1]+tick*h/2
        errors.append(float(r["maximum_error"]))
        assert isfinite(errors[-1]) and 0 <= errors[-1] < 1e-9
        assert int(r["ambiguous"]) == 0
        signs = [s for _,_,s in roots.get(full, [])]
        p, m = signs.count(1), signs.count(-1)
        assert (p,m) == (int(r["positive"]),int(r["negative"]))
        n = balances[k]
        assert p-m == n and p+m >= abs(n) and (p+m-n)%2 == 0
        frames[full] = (p,m)
    assert set(frames) == {(*k,v) for k,v in product(balances, VARIANTS)}
    assert set(roots) <= set(frames)
    baseline(roots, frames)
    future = sum(t>0 for _,_,t,_ in frames)
    constant_errors = sum(t>0 and balances[l,h,t] != balances[l,h,0] for l,h,t in balances)
    witnesses = []
    for label in WINDOWS:
        if details:
            for h in GRIDS:
                tick = round(2/h)
                trace = [balances[label,h,t] for t in range(tick+1)]
                changes = [(t*h/2,n) for t,n in enumerate(trace) if not t or trace[t-1]!=n]
                print(label, h, "elapsed and N", changes, "final counts",
                      [frames[label,h,tick,v] for v in VARIANTS])
        for a,b in combinations(VARIANTS, 2):
            for t in range(1, 17):
                if all(frames[label,h,0,a] == frames[label,h,0,b] and
                       frames[label,h,round(t/8/h),a] != frames[label,h,round(t/8/h),b]
                       for h in GRIDS):
                    witnesses.append((label,a,b,t))
    assert ("C",1,-1,16) in witnesses and ("A",1,-1,16) in witnesses
    for h in GRIDS:
        assert frames["C",h,round(2/h),1] == (3,2)
        assert frames["C",h,round(2/h),-1] == (2,1)
        assert {l for l in WINDOWS if balances[l,h,0] != balances[l,h,round(2/h)]} == {"C","D","F"}
    assert frames["D",.125,8,0] == (4,2) and frames["D",.0625,16,0] == (2,0)
    common = [((l,.125,t), (l,.0625,2*t)) for l,t in product(WINDOWS, range(1,17))]
    assert [(a,balances[a],balances[b]) for a,b in common if balances[a]!=balances[b]] == [
        (("F",.125,7), 0, 1)]
    totals = {k: sum(v) for k,v in frames.items()}
    assert sum(any(totals[a+(v,)] != totals[b+(v,)] for v in VARIANTS)
               for a,b in common) == 12
    assert sum(any(all(totals[k+(v,)] != totals[k+(w,)] for k in pair)
                   for v,w in combinations(VARIANTS,2)) for pair in common) == 71
    if details:
        print("Maximum boundary error", max(errors), "constant prediction failures", constant_errors)
        print("Different counts despite equal initial counts at common ticks", len(witnesses))
    print(f"68   {len(balances)} predicted contours, {len(frames)-future} initial and {future} future "
          f"interior checks. No unresolved readings. Unsigned count varies with hidden interior.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to enable validation")
    main("--details" in sys.argv)
