"""Check the low-gain obstruction for binary pulses. Run via python run.py 163."""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import combinations
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
PI = F(22, 7)


def save(name, labels, rows):
    with (HERE/(name+".csv")).open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(labels.split())
        writer.writerows(rows)


def bounds():
    T, gamma, H, J = F(".9"), F(".5"), F("1.12"), F(".921")
    e = F(".000001")
    yield "time", H/(1+gamma*T/(2*(1+T*T/24))), J
    a = T*(H-J)/gamma
    yield "variation", 2*H*a, (F(".96")**2-a/24)**2
    yield "lower", J, F(".939")-F(".015")
    yield "anchor", H, 6*(F("1.2")**2-1)**2
    yield "upper", H, F("1.4")*(F(8, 3)-2+F("1.2")-F("1.2")**3/3)
    yield "primitive", 3*3*8*PI, 240
    yield "source", 1+3*F("2.01")**2+F(1, 16), 16
    terms = [F(2, 3)**j/factorial(j) for j in range(10)]
    yield "two", sum(terms[:-1])+terms[-1]/(1-F(2, 30)), 2
    yield "close", F(240, 2**224)*2**192, e
    yield "exp8", 2900, sum(F(8**j, factorial(j)) for j in range(19))
    yield "characteristics", (3+(F(1, 4)+16*32)*e)/2900, F(".0011")
    yield "potential", 4+F(".01"), 5
    yield "comparison", 4*PI*(F(".0011")**2+(5*e)**2/2), F(".004")**2
    yield "smooth", J, F(".96")**2
    yield "binary", F(".964")**2, F(".939")


def gains():
    for unit, values in (("raw", ("2.1", "2.2", "2.201", "2.235", "2.4", "2.41", "2.8", "2.9", "3", "27")),
                         ("rms", ("2.2", "2.235"))):
        for g in values:
            raw2 = F(g)**2*(1 if unit == "raw" else F(6237, 466))
            total = 4*PI*raw2*F(466, 6237)
            for density in (F(0), F(2, 9)):
                estimated = PI*raw2*(F(5, 81)-density/12)
                yield (unit, g, raw2, density, estimated, total,
                       int(estimated < F(".939")), int(estimated <= F("1.12") and raw2 <= 9))


def stamp(n, marks):
    bits = [0]*n
    for i in marks:
        bits[i] = 1
    y = [bits[j]+bits[j-1] for j in range(n)]
    runs = sum(x == 1 and y[i-1] == 0 for i, x in enumerate(y))
    quadratic = sum(x*x+x*y[i-1]+y[i-1]**2 for i, x in enumerate(y))
    return runs, max(y), quadratic


def masks():
    for n in (9, 18, 27):
        d = 2*n//9
        counts = Counter()
        for marks in combinations(range(n), d):
            if any(y <= x+1 for x, y in zip(marks, marks[1:]+(marks[0]+n,))):
                continue
            counts[stamp(n, marks)] += 1
        for (r, peak, q), count in sorted(counts.items()):
            yield n, "isolated", r, count, F(peak, 2), F(q, 12*n)
        _, peak, q = stamp(n, range(d))
        yield n, "adjacent", "", 1, F(peak, 2), F(q, 12*n)


if __name__ == "__main__":
    save("bounds", "name left right", bounds())
    save("gains", "unit value raw_squared runs_per_block comparison pulse static protected", gains())
    save("masks", "N family runs count peak mean_square", masks())
