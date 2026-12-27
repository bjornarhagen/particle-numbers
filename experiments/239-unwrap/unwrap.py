"""239. Two groups of four-point phase measurements and integer unwrapping."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PI = F("3.14159265358979323846")
FILES = {"scales": "232-subsequences/constants.csv", "ordinal": "236-ordinal/constants.csv"}


def read(key):
    path = HERE/(key+".csv")
    if not path.is_file():
        path = HERE.parent/FILES[key]
    with path.open(newline="") as stream:
        return {row["item"]: (F(row["lower"]), F(row["upper"])) for row in csv.DictReader(stream)}


def save(name, keys, data):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(keys.split())
        writer.writerows(data)


def down(t, bits=72):
    return F(floor(t*2**bits), 2**bits)


def rounded(lo, hi):
    return down(lo, 80), -down(-hi, 80)


def sqrt(t):
    return F(isqrt(floor(t*2**144)), 2**72)


def atan_fraction(x):
    assert 0 <= x <= 1
    y = x/(1+sqrt(1+x*x))
    return 2*sum((-1)**j*y**(2*j+1)/(2*j+1) for j in range(36))/PI


def angle(t):
    a = abs(t)
    x = F(1, 2)-atan_fraction(a) if a <= 1 else atan_fraction(1/a)
    return down(x if t >= 0 else 1-x, 60)


def nearest(x):
    return floor(x+F(1, 2))


@lru_cache(None)
def cotangent(x):
    theta = x*PI
    if x == 0:
        return None
    def part(k):
        return sum((-1)**(j//2)*theta**j/factorial(j) for j in range(k, 33, 2))
    return part(0)/part(1)


def mock(t, n, e):
    c = cotangent(t*n-nearest(t*n))
    if c is None:
        return None
    return down(F(1, 3)+3*c/n+F(e*(-1)**n, n**2))


def recover(y):
    ratios = []
    for j in (0, 4, 8):
        a, b, c, d = y[j:j+4]
        if None in (a, b, c, d) or a == c or b == d:
            ratios.append(F(0))
        else:
            ratios.append((a-b)*(c-d)/((a-c)*(b-d)))
    r = sorted(ratios)[1]
    u = sqrt(4*r-1) if 4*r > 1 else F(0)
    if u == 0:
        return F(3, 8), F(0), True

    estimate = angle(1/u)
    phases = []
    for j in (0, 4, 8):
        a, b, c = y[j:j+3]
        if None in (a, b, c) or b == c:
            phases.append(F(0))
        else:
            v = (a-b)/(b-c)
            phases.append((angle((2*r*(v+1)-1)/u)-j*estimate) % 1)

    def distance(p):
        return sum(abs(p-v-nearest(p-v)) for v in phases)
    return estimate, min(phases, key=distance), False


def unwrap(n, y):
    s = isqrt(n)
    est, first, a = recover(y[:12])
    est2, second, b = recover(y[12:])
    diff = second-first
    bridge = (diff+nearest(s*est-diff))/s
    final = (first+nearest(n*bridge-first))/n
    direct = (first+nearest(n*est-first))/n
    return est, est2, first, second, bridge, final, direct, int(a)+int(b)


def samples(t, n, e):
    return [mock(t, m+i, e) for m in (n, n+isqrt(n)) for i in range(12)]


def separation(a, b):
    return min(min((k*a) % 1, 1-(k*b) % 1) if floor(k*a) == floor(k*b) else F(0)
               for k in range(1, 12))


def run():
    constants, trials, controls = [], [], []
    def note(key, lo, hi=None):
        constants.append((key, *rounded(lo, lo if hi is None else hi)))

    def test(key, x, active=True):
        controls.append((key, *rounded(x, x), int(x > 0) if active else ""))

    wave = read("ordinal")
    a, b = read("scales")["lambda"]
    sep = separation(a, b)
    note("spacing", sep)
    test("branch", min(a-F(".387"), F(".388")-b))
    test("spacing", sep-F(".05"))
    assert wave["short_spacing"][0] <= sep <= wave["short_spacing"][1]
    bound = [pi*wave["amplitude"][i]*wave["sine"][i]**2*wave["cosine"][i]/2
             for i, pi in enumerate((PI, PI+F(1, 10**20)))]
    note("leading", *bound)
    test("derivative", bound[0]-1)

    def observe(label, t, n, e, style, data, aligned=None):
        vals = [F(10**6) if x is None and style == "large" else x for x in data]
        estimates = unwrap(n, vals)
        j = len(trials)+1
        trials.append((j, label, t, n, isqrt(n), e, style, *estimates))
        bridge, final, direct, flags = estimates[4:]
        test(f"bridge_{j}", F(1, 2)-isqrt(n)*abs(bridge-t), label == "regular" and n >= 4096)
        error = n*abs(final-t)
        test(f"branch_{j}", F(1, 2)-error, label == "regular" and n >= 4096)
        if label == "regular":
            test(f"scaled_{j}", 100-n*error, n >= 4096)
        else:
            test(f"alias_{j}", error-F(1, 2))
            test(f"shift_{j}", 100-n*n*abs(final-aligned))
        return n*abs(direct-t)

    direct_errors = []
    for t in (F(31, 80), F(37, 96), F(8, 21)):
        key = f"spacing_{t.numerator}"
        sep = separation(t, t)
        note(key, sep)
        test(key, sep-F(".04"))
        for n in (256, 4096, 53760, 1048576):
            for e in (0, 1):
                data = samples(t, n, e)
                if n == 53760:
                    assert data[0] is None
                for style in (("missing", "large") if None in data else ("plain",)):
                    direct_errors.append(observe("regular", t, n, e, style, data))
    test("direct_failure", max(direct_errors)-F(1, 2))

    t = F(31, 80)
    for s in (320, 1280):
        n = s*s+1
        other = t+F(1, n)
        centered = samples(t, n, 0)
        shifted = samples(other, n, 0)
        assert None not in centered+shifted
        size = n*s*max(abs(x-y) for x, y in zip(centered, shifted))
        note(f"alias_size_{s}", size)
        test(f"proximity_{s}", 1000-size)
        observe("alias", t, n, 0, "plain", shifted, other)

    save("constants", "item lower upper", constants)
    save("trials", "id law lambda n step error node E E2 phase phase2 refined final direct fallback", trials)
    save("controls", "test lower upper passed", controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
