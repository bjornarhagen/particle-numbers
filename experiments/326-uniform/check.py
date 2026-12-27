"""Independently reconstruct the finite cutoffs and both image positions."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


BASE = Path(__file__).resolve().parent


def read(name, header, original=None):
    file = BASE / name
    if original and not file.is_file():
        file = BASE.parent / original
    with file.open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == header.split(), name
        rows = list(data)
        assert all(len(row) == len(header.split()) for row in rows), name
        return rows


def certificates():
    arcs = read("arcs312.csv", "start end quantity index minimum allowance margin B2 derivative_error",
                "312-regions/arcs.csv")
    assert [r[2] for r in arcs] == ["J", "-J'", "-J", "J'", "J"]
    assert [int(r[0]) for r in arcs] == [0, 342, 356, 632, 650]
    end = 0
    values = []
    for start, stop, q, _, v, e, margin, _, de in arcs:
        assert int(start) == end < int(stop)
        end = int(stop)
        assert 0 <= int(de)*4 <= 5*10**6
        assert int(v)-int(e) == int(margin) > 0 and int(e) >= 0
        if "'" not in q:
            assert 200*int(margin) > 10**6
            values.append((int(start), end, q == "J"))
    assert end == 1610 and 7*end >= 44*256
    capture = read("capture316.csv", "time H12 R_lower R_upper C_lower C_upper sign",
                   "316-boundary/capture.csv")
    t, h, _, _, lo, hi, s = map(int, capture[-1])
    assert t == 72 and s == -1 and lo <= hi < 0
    assert 0 < h <= 85*10**5 and h*20000 <= 10**12
    thresholds = read("thresholds323.csv",
                      "root W_low W_high p0_low p0_high p1_low p1_high "
                      "shift0_low shift0_high shift1_low shift1_high",
                      "323-transition/thresholds.csv")
    assert [r[0] for r in thresholds] == ["a", "b"]
    for root, *r in thresholds:
        w, x, p, q, u, v, a, b, c, d = map(int, r)
        assert 0 < w <= x and x-w < 1000, root
        assert 0 < p <= q and u <= v < 0 and 0 < a <= b and 0 < c <= d, root
    return values


def constants():
    def exp_lower(x):
        y = 1
        for n in range(55, 0, -1):
            y = 1+y*x/n
        return y

    pi_low, pi_high = F(157, 50), F(22, 7)
    assert sum(F((-1)**k, (2*k+1)*d**(2*k+1))
               for k in range(4) for d in (2, 3)) > pi_low/4
    # The velocity and its spatial derivative are sums of orthogonal modes.
    amps = (2, 1)
    ux2 = sum(F(a*a, 2) for a in amps)
    e02 = sum(F((n*a)**2, 32) for n, a in enumerate(amps, 1))
    assert 4*ux2 == 10 and e02 == F(1, 4)
    assert 2*9 > 10 and 2*(F(125-8, 3)-3)**2 > 100*pi_high**2
    after20 = F(11, 40)
    assert 939 < 4000*pi_low*after20**2
    f0, f20 = 3*25-2, 3*F(81, 25)-2
    assert f0 >= f20 >= 2
    assert f0**2*ux2 < 116**2 and e02 < 464**2 and 116*4 == 464
    assert after20*f20*4 < F(17, 2)
    assert exp_lower(F(72-20, 4)) > 2*464

    h = F(85, 10**7)
    assert F(27, 25)**2 > F(15, 13) and F(23, 100)**2 < F(13, 240)
    dx = h*(F(27, 25)+F(25, 23))
    assert 9+F(1, 16) < 10 and dx*(dx+80*pi_high) < F(49, 10000)
    a = F(1, 400)
    assert 6*a-a**3 > F(6, 500) and 2-a*a > F(198, 100)
    rho = F(24, 25)
    assert 16*rho*rho < 15
    assert 12*h < rho/500 and 12*h+F(1, 2) < rho*F(99, 100)
    assert 4*F(16+7, 100) < rho*F(99, 100) and F(1, 4)+F(7, 100) < 1
    assert pi_low/2 > 2*4*a

    # Compare constant and linear terms for L, and constant and quadratic
    # terms for Q. Dividing the negative test by w² gives the worst case w=1.
    assert exp_lower(F(18)) > 60000000 and exp_lower(F(3, 2)) > 4
    assert 60000000*4 > 200*(1000000+F(36, 5))
    assert 20*25+58*F(81, 25) < 700 and 8*F(81, 25) < 700
    loss = F(1, 32)
    assert (F(4, 25)-loss)*(500000-loss)*2 > 350**2
    assert (F(1, 2)-loss)**2 > 2*loss
    assert (1+loss)*32 == 33 and 2*32 == 8**2
    assert 500000 > loss+33+350*8


def verify_times(values, details):
    def positive(i):
        # Compare [i*3.14/16−1/400, i*22/(7*16)+1/400] to [a,b]/256.
        for a, b, sign in values:
            if 800*a <= 256*(157*i-2) and 256*(550*i+7) <= 2800*b:
                return sign
        return None

    rows = read("cutoffs.csv", "k j first second result")
    assert len(rows) == 96
    expected = {(k, j) for k in range(2, 5) for j in range(32)}
    codes = {}
    errors = []
    for cycle, index, first, second, saved in rows:
        k, j = int(cycle), int(index)
        expected.remove((k, j))
        time = 32*k+j  # units of π/4
        # At ±2π the origins T+2π and T−2π differ by half a turn.
        a, b = ((time+4*x) % 32 for x in (2, -2))
        if (a, b) != (int(first), int(second)):
            errors.append((k, j, "indices"))
        pair = positive(a), positive(b)
        if j in (0, 16):
            answer = "tick"
        elif time*157 < 78*200:
            answer = "early"
        elif j in (8, 24):
            answer = "image"
        elif None in pair:
            answer = "arc"
        else:
            assert min(2*time % 16, (-2*time) % 16) >= 2
            answer = {(True, True): "all", (False, False): "all",
                      (False, True): "three", (True, False): "negative"}[pair]
        if answer != saved:
            errors.append((k, j, "expected", answer, "got", saved))
        codes[k, j] = answer
    assert not expected
    for k, target in ((2, 2), (3, 25), (4, 28)):
        pending = []
        for j in range(32):
            result = codes[k, j]
            if result in ("arc", "early", "image"):
                pending.append(j)
            elif any(codes[m, j] != result for m in range(k+1, 5)):
                errors.append((k, j, "changed later"))
        if 32-len(pending) != target:
            errors.append((k, "expected", target, "certified", 32-len(pending)))
        if k == 4 and pending != [8, 15, 24, 31]:
            errors.append((k, "open offsets", pending))
        if k >= 3:
            for j, goal in ((4, "three"), (20, "negative")):
                if codes[k, j] != goal:
                    errors.append((k, j, "missed", goal))
        if details:
            print("326 cycle", k, "certified", 32-len(pending), "unresolved indices", pending)
    return errors


def verify_images(details):
    rows = read("collisions.csv", "m s D hits free distance v1 v2 derivative1 derivative2")
    expected = {(m, s, d) for m in (2, 6) for s in (1, -1)
                for d in (0, F(1, 10), F(1, 1 << 20), F(1, 1 << 80))}
    assert len(rows) == len(expected) == 16
    errors = []
    for midpoint, sign, offset, count, *rest in rows:
        m, s, d = int(midpoint), int(sign), F(offset)
        key = m, s, d
        expected.remove(key)
        # Work in pairs (coefficient of π mod 8, offset), starting at p.
        upper, lower, time = (2, d), (6, -d), (m, -s*d)
        distance = {}
        for j in (1, -1):
            image = ((upper[0]+2*j*time[0]) % 8, upper[1]+2*j*time[1])
            assert image[0] == lower[0]
            distance[j] = abs(image[1]-lower[1])
            assert distance[j] < 12
        free = [j for j in distance if distance[j] > 0]
        if 2-len(free) != int(count):
            errors.append((key, "hits"))
        if not d:
            if free or any(rest):
                errors.append((key, "double collision"))
            continue
        assert free == [-s] and distance[-s] == 4*d
        j = free[0]
        if int(rest[0]) != j or F(rest[1]) != distance[j]:
            errors.append((key, "free image"))
        for i, divisor in enumerate((64, 128)):
            predicted = F(1, 4)+F(j*(divisor-64), divisor**2)
            assert predicted > 0
            # Moving coordinates give A+v(r'-1)=0.
            movement = (predicted-F(1, 4))/predicted
            if F(rest[i+2]) != predicted or F(rest[i+4]) != movement:
                errors.append((key, divisor, "slope or derivative"))
            if (i == 0 and movement) or (i == 1 and 100*abs(movement) <= 1):
                errors.append((key, divisor, "movement test"))
    assert not expected
    if details:
        print("326 checked both images in 16 models and both slopes in each single collision")
    return errors


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    constants()
    failures = verify_times(certificates(), args.details)+verify_images(args.details)
    print("326 checked the bounds, 96 offsets and 16 collision models. Misses", failures)
    assert not failures, failures
