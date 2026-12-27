"""Check explicit time bounds and the geometry of a single image collision."""
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path


BASE = Path(__file__).resolve().parent
LOW, HIGH = F("3.14"), F(22, 7)


def prior(study, table):
    local = BASE / (table+study[:3]+".csv")
    file = local if local.is_file() else BASE.parent / study / (table+".csv")
    with file.open(newline="") as f:
        return list(csv.DictReader(f))


def inputs():
    arcs = prior("312-regions", "arcs")
    start = [0, 342, 356, 632, 650, 1610]
    signs = []
    for i, row in enumerate(arcs):
        assert [int(row[c]) for c in ("start", "end")] == start[i:i+2]
        assert row["quantity"] == ["J", "-J'", "-J", "J'", "J"][i]
        assert int(row["derivative_error"]) <= 1250000
        assert int(row["margin"]) == int(row["minimum"])-int(row["allowance"])
        assert int(row["margin"]) > 0
        if i % 2 == 0:
            assert int(row["margin"]) > 5000
            signs.append((F(start[i], 256), F(start[i+1], 256), -1 if i == 2 else 1))
    assert len(arcs) == 5
    last = prior("316-boundary", "capture")[-1]
    assert int(last["time"]) == 72 and int(last["C_upper"]) < 0 and last["sign"] == "-1"
    assert 0 < int(last["H12"]) <= 8500000
    roots = prior("323-transition", "thresholds")
    assert [r["root"] for r in roots] == ["a", "b"]
    for r in roots:
        for name in ("W", "p0", "shift0", "shift1"):
            assert 0 < int(r[name+"_low"]) <= int(r[name+"_high"])
        assert int(r["p1_low"]) <= int(r["p1_high"]) < 0
    return signs


def estimates():
    def atan(x):
        return x-x**3/3+x**5/5-x**7/7

    def exp_below(x):
        return sum(x**k/factorial(k) for k in range(51))

    assert 4*(atan(F(1, 2))+atan(F(1, 3))) > LOW
    assert 8*LOW*(2**2-1)**2/4 > 10*HIGH
    cost = F(5**3-2**3, 3)-(5-2)
    assert 2*cost**2 > (10*HIGH)**2
    assert F(".939")/(4*LOW) < F(".275")**2
    launch = F(2**2+1**2, 2)
    assert 8*launch/2 == 10 and launch == F(5, 2)
    assert (F(2, 4)**2+F(1, 2)**2)/2 == F(1, 2)**2
    for r, size in ((F(5), 73), (F(9, 5), F("7.72"))):
        assert max(abs(2-k*x*x) for x in (0, r) for k in (1, 3)) <= size
    assert 73**2*F(5, 2) < 116**2 and 4*116 == 464
    assert F("7.72")*F(".275") < F(17, 8)
    assert F(17, 2)+464/exp_below(F(13)) < 9
    h = F(".0000085")
    assert F("1.08")**2 > F(15, 13) and F(".23")**2 < F(13, 240)
    d = h*(F("1.08")+F(1, 4)/F(".23"))
    assert 9+F(1, 16) < 10 and d*d+8*HIGH*10*d < F(".07")**2
    angle = F(1, 400)
    assert F(".96")**2 < F(15, 16) < 1
    assert angle-angle**3/6 > F(".002") and 1-angle**2/2 > F(".99")
    assert F(".002")*F(".96") > 12*h
    assert F(".99")*F(".96")-12*h > F(1, 2)
    assert F(".99")*F(".96")/4-F(".07") > F(".16")
    assert F(1, 4)+F(".07") < 1 and LOW/2 > 2*F(".01")
    assert exp_below(F(18)) > 60000000 and exp_below(F(3, 2)) > 4
    assert (F(".005")*60000000*4-F("7.2"))/2 > 500000
    assert F(20*25, 2)+(78-20)*F(9, 5)**2/2 < 350 and F(9, 5)**2/2 < F(350, 8)
    e = F(1, 32)
    assert F(".16")-e-F(350**2)/(2*(500000-e)) > 0
    assert (F(1, 2)-e)**2/2 > e
    assert (1+e)/e == 33 and 2/e == 8**2 and 33+8*350+e < 500000


def cutoffs(signs):
    def sign(n):
        lo = n*LOW/16-F(1, 400)
        hi = n*HIGH/16+F(1, 400)
        return next((s for a, b, s in signs if a <= lo and hi <= b), 0)

    for k in (2, 3, 4):
        for j in range(32):
            first, second = (8+j) % 32, (24+j) % 32
            if not j % 16:
                code = "tick"
            elif LOW*(8*k+F(j, 4)) < 78:
                code = "early"
            elif not j % 8:
                code = "image"
            else:
                a, b = sign(first), sign(second)
                if not a or not b:
                    code = "arc"
                elif a == b:
                    code = "all"
                else:
                    code = "three" if a < 0 else "negative"
            yield k, j, first, second, code


def collisions():
    for m in (2, 6):
        for s in (-1, 1):
            for d in (F(0), F(1, 10), F(1, 2**20), F(1, 2**80)):
                # p + 2jT minus the lower crossing -p, modulo 8π.
                distances = {}
                for j in (-1, 1):
                    assert (4+2*j*m) % 8 == 0
                    distances[j] = abs(2*(1-j*s)*d)
                    assert distances[j] < 4*LOW
                hits = [j for j in distances if not distances[j]]
                if not d:
                    assert len(hits) == 2
                    yield (m, s, d, 2)+("",)*6
                    continue
                assert hits == [s] and distances[-s] == 4*d
                j = -s
                a = F(1, 4)
                levels = [F(1, 64), F(1, 128)]
                slopes = [a+j*f-64*j*f*f for f in levels]
                assert min(slopes) > 0
                rates = [1-a/v for v in slopes]
                assert rates[0] == 0 and abs(rates[1]) > F(1, 100)
                yield m, s, d, len(hits), j, distances[j], *slopes, *rates


def save(name, header, rows):
    with (BASE / name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    estimates()
    records = list(cutoffs(inputs()))
    models = list(collisions())
    save("cutoffs.csv", "k j first second result", records)
    save("collisions.csv", "m s D hits free distance v1 v2 derivative1 derivative2", models)
    decisions = {}
    for k, j, _, _, result in records:
        if result not in ("early", "image", "arc"):
            decisions[k, j] = result
    counts = [sum((k, j) in decisions for j in range(32)) for k in (2, 3, 4)]
    print("326 certified offsets", counts, "collision controls", len(models))
    assert counts == [2, 25, 28]
    assert [j for j in range(32) if (4, j) not in decisions] == [8, 15, 24, 31]
    for k in (3, 4):
        assert decisions[k, 4] == "three" and decisions[k, 20] == "negative"
    for (k, j), result in decisions.items():
        assert decisions[4, j] == result
