"""Bound zero locations inside bilinear patches. Run python run.py 127."""
from collections import Counter
import csv
from pathlib import Path
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
GRID, N, C = 1 << 36, 3456, 128
MARKS = {
    "119A": (0, 1, 6, 10, 12, 19),
    "119B": (0, 6, 7, 12, 16, 25),
    "119C": (0, 2, 5, 12, 20, 23),
    "119D": (0, 2, 5, 9, 12, 21),
    "121A": (0, 1, 3, 9, 12, 22),
    "121B": (0, 1, 3, 13, 19, 22),
    "121C": (0, 2, 4, 9, 12, 18),
    "121D": (0, 2, 4, 9, 18, 21),
}
TRIPLES = ("026", "017", "028", "037", "038")
EVENT = "study case tick site positive negative time_lo time_hi space_lo space_hi"
MATCH = ("triple ring q orientation tick source target distance predict_pos predict_neg "
         "actual_pos actual_neg shifted_pos shifted_neg time_min time_max space_min space_max")
PROFILE = "pair tick offset actual prediction"


class Cell(NamedTuple):
    positive: int
    negative: int
    time: tuple
    space: tuple


EMPTY = Cell(0, 0, (0, GRID), (0, GRID))


def bracket(a, b, c, d):
    """Trap the unique zero of det(lerp(a,b),lerp(c,d)) when signs permit."""
    def sign(k):
        t = GRID-k
        x, y = t*a[0]+k*b[0], t*a[1]+k*b[1]
        u, v = t*c[0]+k*d[0], t*c[1]+k*d[1]
        gap = x*v-y*u
        error = 2*GRID*(abs(x)+abs(y)+abs(u)+abs(v)+4*GRID)
        return int(gap > error)-int(gap < -error)

    def approach(start, stop):
        expected = sign(start)
        while abs(start-stop) > 1:
            middle = (start+stop)//2
            if sign(middle) == expected:
                start = middle
            else:
                stop = middle
        return start

    if sign(0)*sign(GRID) != -1:
        return 0, GRID
    lo, hi = approach(0, GRID), approach(GRID, 0)
    assert lo < hi
    return lo, hi


def locate(p, n, corners):
    if p+n != 1:
        return Cell(p, n, (0, GRID), (0, GRID))
    a, b, c, d = corners
    return Cell(p, n, bracket(a,b,d,c), bracket(a,d,b,c))


def events():
    for study in ("119", "121", "124"):
        with (HERE/("patches"+study+".csv")).open() as f:
            for r in csv.DictReader(f):
                assert int(r["unresolved"]) == 0
                label = r["case"]
                if study == "124" and label not in TRIPLES:
                    continue
                p, n = int(r["positive"]), int(r["negative"])
                if p+n:
                    corners = [(int(r[v+"x"]), int(r[v+"y"])) for v in "abcd"]
                    yield (study, label, int(r["tick"]), int(r["site"])), locate(p,n,corners)


def transform(cell, sign):
    if sign > 0:
        return cell
    lo, hi = cell.space
    return Cell(cell.negative, cell.positive, cell.time, (GRID-hi, GRID-lo))


def distance(site, marks):
    # Distances on the cell-index circle to closed runs of marked sites.
    return min(min((j-C*q-C+1) % N, (C*q-j) % N) if j//C != q else 0
               for j in (site, (site+1) % N) for q in marks)


def displacement(x, y):
    left, right = x[0]-y[1], x[1]-y[0]
    return max(0, left, -right), max(right, -left)


def placements(triple):
    for label, marks in MARKS.items():
        for q in marks:
            for sign in (1,-1):
                used = {(q+sign*int(t)) % 27 for t in triple}
                if used.issubset(marks):
                    yield label, q, sign, set(marks)-used


def matches(cells):
    for triple in TRIPLES:
        for label, q, sign, extra in placements(triple):
            for (study, case, t, j), cell in cells.items():
                if study != "124" or case != triple:
                    continue
                site = (C*q+j if sign > 0 else C*(q+1)-2-j) % N
                predict = transform(cell, sign)
                actual = cells.get((label[:3],label[-1],t,site), EMPTY)
                control = cells.get((label[:3],label[-1],t,(site+C)%N), EMPTY)
                m = distance(site, extra)
                delta = ("",)*4
                if predict[:2] == actual[:2] and sum(predict[:2]) == 1:
                    delta = (*displacement(predict.time, actual.time),
                             *displacement(predict.space, actual.space))
                if m >= t:
                    assert predict[:2] == actual[:2]
                    assert delta[0] in ("",0) and delta[2] in ("",0)
                yield (triple,label,q,sign,t,j,site,m,*predict[:2],*actual[:2],*control[:2],*delta)


def profiles(cells):
    values = Counter()
    for (study, name, t, j), event in cells.items():
        slot = min((j+1) % C, (-j-1) % C)
        values[study+name,t,slot] += event.positive-event.negative
    for t, slot in sorted({(t,r) for _,t,r in values}):
        def g(label):
            return values[label,t,slot]
        a,b,c,d,e = (g("124"+triple) for triple in TRIPLES)
        for pair, pred in zip(("119AB","119CD","121AB","121CD"),
                              (-a+b-c,-a+d+c,c-e,c-e),strict=True):
            diff = g(pair[:4])-g(pair[:3]+pair[-1])
            if diff or pred:
                yield pair,t,slot,diff,pred


def write(name, header, records):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        for row in records:
            assert len(row) == len(header.split())
            writer.writerow(row)


def main():
    cells = dict(events())
    write("events", EVENT, ((*key,*c[:2],*c.time,*c.space) for key,c in sorted(cells.items())))
    write("matches", MATCH, matches(cells))
    write("profiles", PROFILE, profiles(cells))


if __name__ == "__main__":
    main()
