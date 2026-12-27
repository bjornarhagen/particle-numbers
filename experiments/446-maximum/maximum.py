"""Bound a single early reversal from the two archived calculations."""
import csv
import hashlib
from fractions import Fraction as F
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
STEPS = "327c44efdf2471f1cc93695a8d88f1dee1a65d34a1fbc73e2053215ca3cd454b"
RATES = "cfa9364289d75090d884ec1eb168531144b18d55011ed706c8fc4cf7dfd28406"
G, C, T = 2**96, 10**24, 10**18
S = 5*G
A, D, L = F(".46645413"), F(".00000017206649"), F("2.77258872")
TURN, RETURN = (L-1)/A, L/A
MISSES = []


def test(label, ok):
    if not ok:
        MISSES.append(label)


def upper(x, scale=C):
    return -(-x*scale//1)


def read(study, filename, digest, fields, first, count):
    path = HERE/filename
    if not path.is_file():
        path = HERE.parent/study/filename
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest
    rows = csv.reader(data.decode("ascii").splitlines())
    names = fields.split()
    assert next(rows) == names
    out = [tuple(map(int, row)) for row in rows]
    assert len(out) == count
    assert all(len(row) == len(names) and row[0] == i for i, row in enumerate(out, first))
    return out


def write(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def taylor(x, n):
    return sum(x**j/factorial(j) for j in range(n+1))


def estimates():
    assert F("3.75") < TURN < F("3.875") and F("5.9") < RETURN < 6
    assert F("-.1") < L-1-4*A < L-1-F("3.75")*A < F(".024")
    assert taylor(F("3.75")*A, 7) > F("5.7")
    assert 4*A < F("1.9")
    x = F("1.9")
    assert taylor(x, 20)+2*x**21/factorial(21) < F("6.7")
    assert A*D*F(".976")*F("5.7")/32 > F("1.39e-8")
    assert A*D*F("1.1")*F("6.7")/32 < F("1.9e-8")
    assert taylor(F("5.9")*A, 6) > 14 and L-1-F("5.9")*A < F("-.97")
    assert 14*D*F(".97")/32 > F("7e-8")+F("1.01e-10")
    assert 2*F("3.5")**36/factorial(36) < F("1e-15")
    assert 2*F(".06")**17/factorial(17) < F("1e-15")
    assert 4*D*F("1e-15") < F("1e-21")
    assert 4*sum(m*m for m in range(-192, 193)) < (8*600)**2
    assert 3*(2+F(1, 32))**2-1 < 12 and 6*(2+F(1, 32)) < 13


def curvature():
    rows = read("443-equal", "steps.csv", STEPS,
                "n b v e0 e1 e2 j d2 peak cap complete96 finite96 k96 fit24 transfer24 slack24",
                1, 352)
    k = F(upper(F("1e-17"), G), G)
    c = F("2e-15")
    h = max(abs(t-D*RETURN/32) for t in (F("3.19611682e-8"), F("3.19611684e-8")))
    out = []
    for n, _, _, e0, e1, e2, _, _, _, cap, y96, _, k96, fit, transfer, slack in rows[:56]:
        assert 0 < cap <= 2*S and 0 < 32*y96 < G and min(e0, e1, e2, fit) >= 0
        y, u = F(y96, G), F(e0+e1+64*e2, 64*S**3)
        k = F(upper(k+(12*y+u)/8, G), G)
        assert k*G == k96 and upper(k+y/4) == transfer
        assert slack == 10**14-10**12-fit-transfer > 0
        p, q = F(fit, C), F(transfer, C)
        h += (p+q+F("1e-21"))/8
        if n == 31:
            turn_error = (p+q)/F("1.3e-8")
        if n <= 32:
            c += (12*k+13*600*y+72*u)/8
            acc = c+(k+y/4)/2+12*y+u
            bounds = upper(c), upper(acc), upper(acc+136*p)
            test((n, "state"), y < F("1e-15"))
            test((n, "characteristics"), k < F("1e-13"))
            test((n, "residual"), upper(u) < 10**11)
            test((n, "acceleration"), bounds[1] < 10**14)
            if n >= 31:
                test((n, "curvature sign"), bounds[2] < 9*10**14)
        else:
            bounds = 0, 0, 0
        out.append((n, upper(u), *bounds, upper(h)))
    return out, turn_error


def log_ratio(r):
    x = (r-1)/(r+1)
    assert 0 < x < 1
    v = sum(2*x**i/i for i in range(1, 17, 2))
    return v, v+2*x**17/(17*(1-x*x))


def decimal_pair(lo, hi):
    # Both bounds on one endpoint must give the same last digit.
    left, right = lo[0]*T//1, upper(hi[1], T)
    assert left == lo[1]*T//1 and right == upper(hi[0], T)
    assert left <= right
    return left, right


def models():
    data = read("427-drift", "coefficients.csv", RATES, "index low24 high24", 0, 14)
    slow, fast, gap, ratio = [(F(x, C), F(y, C)) for _, x, y in data[4:8]]
    assert F(".46") < slow[0] <= slow[1] < fast[0] <= fast[1] < F(".48")
    assert gap == (fast[0]-slow[1], fast[1]-slow[0])
    assert gap[0] > 0
    assert ratio[0]*C == (fast[0]*C)//slow[1]
    assert ratio[1]*C == upper(fast[1]/slow[0])
    base = 8*sum(F(1, j*3**j) for j in range(1, 65, 2))
    log16 = (base, base+F(9, 65*3**65))
    early = tuple(x/slow[1] for x in log16)
    late = tuple(x/slow[0] for x in log16)
    short = tuple(x/gap[1] for x in log_ratio(ratio[0]))
    long = tuple(x/gap[0] for x in log_ratio(ratio[1]))
    turn_lo = early[0]-long[1], early[1]-long[0]
    turn_hi = late[0]-short[1], late[1]-short[0]
    return [decimal_pair(turn_lo, turn_hi), decimal_pair(early, late),
            decimal_pair(short, long), (0, 0)]


def windows(steps, turn_error):
    return_error = F(steps[47][-1], C)/F("7e-8")
    radii = (turn_error, return_error, turn_error+return_error)
    centers = (TURN, RETURN, RETURN-TURN)
    actual = [(int((x-e)*T//1), upper(x+e, T)) for x, e in zip(centers, radii)]
    gain_error = F(steps[31][-1], C)
    x = L-1
    lo = taylor(x, 48)
    peak = (lo*D/(32*A), (lo+2*x**49/factorial(49))*D/(32*A))
    actual.append(decimal_pair(tuple(v-gain_error for v in peak),
                               tuple(v+gain_error for v in peak)))
    rows = [(i, *a, *b) for i, (a, b) in enumerate(zip(actual, models()))]
    for i, left, right, lo, hi in rows[:3]:
        difference = max(abs(hi-left), abs(right-lo))
        test((i, "time"), difference < (4 if i == 2 else 2)*10**14)
        test((i, "sharper time"), difference < 10**13)
    test("gain", 67*10**9 < actual[-1][0] <= actual[-1][1] < 69*10**9)
    return rows


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    estimates()
    data, radius = curvature()
    results = windows(data, radius)
    write("curvature.csv", "n u24 c24 a24 perturb24 h24", data)
    write("windows.csv", "index low high model_low model_high", results)
    print("446 checked", len(data), "steps and", len(results), "intervals.")
    print("Misses", MISSES)


if __name__ == "__main__":
    main()
