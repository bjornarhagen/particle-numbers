"""Independently bound the quadratic reference and replay its complete cover."""
import argparse
import csv
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import ceil, comb, floor, isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
staged = HERE/"replay248.py"
CHECK = run_path(str(staged if staged.exists() else HERE.parent/"248-global"/"check.py"))
S, Q, DEN = 2**80, 2**128, CHECK["DEN"]
D = R(129, 1048576)


def table(filename, header):
    with (HERE/(filename+".csv")).open(newline="") as file:
        reader = csv.DictReader(file)
        assert reader.fieldnames == header.split()
        for r in reader:
            assert None not in r and None not in r.values()
            yield r


def trajectories(center):
    # 248's checker proves initial data, joins, rounding and complete
    # space-time convolutions for each of three different input waves.
    m, w, a = [CHECK["candidates"](b) for b in (center-D, center, center+D)]
    for _ in range(208):
        field, bounds, sums = next(w)
        low, lo, _ = next(m)
        high, hi, _ = next(a)
        p, r, total = [], [], 0
        for i in range(17):
            p.append([hi_i-lo_i for hi_i, lo_i in zip(high[i], low[i])])
            twice = [hi_i+lo_i for hi_i, lo_i in zip(high[i], low[i])]
            r.append([v-2*f for v, f in zip(twice, field[i])])
            total += sum(map(abs, twice))
        norms = [sums]+[{k: v/2 for k, v in CHECK["sums"](row).items()} for row in (p, r)]
        yield (field, p, r), (*bounds, lo[2], hi[2]), norms, R(total, 2*S)
    yield next(w)


def rem(bounds, order):
    value = R(0)
    for a, b, c in product(range(3), repeat=3):
        if a+b+c < 3:
            continue
        for i in range(order+1):
            for j in range(order-i+1):
                count = comb(order, i)*comb(order-i, j)
                value += count*bounds[a][i]*bounds[b][j]*bounds[c][order-i-j]
    return value


def up(v):
    return R(-(-v*Q//1), Q)


def advance(line, j, old, bounds, moments, mid):
    y, z, stress, f0, f1, g2, g3 = old
    u, v, full, left, right = bounds
    w, p, r = moments
    assert min(full, left, right, mid, *(k for m in moments for k in m)) >= 0
    n = [rem(moments, i) for i in range(3)]
    assert n == [R(line["N"+str(i)]) for i in range(3)]
    factor = CHECK["growth"](u, v)
    i, side = R(full, DEN), R(left+right, DEN)
    y = up(factor*(y+i))
    z = up(factor*(z+side+n[0]/16))
    cap = min(R(1, 4096), (R(1, 384)-p[0]-r[0])/5)
    assert y+z < cap
    assert y == R(line["Y0"]) and z == R(line["Y1"])
    fail = False
    if stress is None:
        assert not line["stress"]
    else:
        add = p[0]**2*(3*mid+p[0])/16+R(max(left, right), DEN)
        stress = up(factor*(stress+add))
        assert stress == R(line["stress"])
        if stress >= cap:
            fail, stress = True, None
    if j <= 71:
        e = 5*(y+z)
        x, xx = (sum(m[k] for m in moments) for k in (1, 2))
        f0 = up(f0+R(135, 16)*y+28*i)
        f1 = up(f1+R(135, 16)*z+28*side+n[0]/16)
        f = f0+f1
        g2 = up(g2+28*96*(i+side)+(n[1]+27*f+18*x*e)/16)
        third = 6*e*x*x+18*(xx*e+2*x*f+f*f)+27*g2+n[2]
        g3 = up(g3+28*96**2*(i+side)+third/16)
        assert (f0, f1, g2, g3) == tuple(R(line[k]) for k in ("f0", "f1", "g2", "g3"))
    else:
        assert not any(line[k] for k in ("f0", "f1", "g2", "g3"))
    return (y, z, stress, f0, f1, g2, g3), fail


def horner(data, s):
    a, b = s.numerator, s.denominator
    v, u, weight = [0]*257, data[-1], 1
    for row in data[-2::-1]:
        weight *= b
        v = [r*a+q*b for r, q in zip(v, u)]
        u = [x*a+y*weight for x, y in zip(u, row)]
    return u, [16*x for x in v], S*weight


def audit_box(record, data, norms, state):
    part, side = int(record["part"]), int(record["chart"])
    w, p, r = norms
    y0, y1, _, f0, f1, g2, g3 = state
    e, f = 5*(y0+y1), f0+f1
    visits = resolved = failed = max_t = max_x = 0
    margin = None
    evaluate = CHECK["evaluate"]

    @lru_cache(maxsize=128)
    def tick(s):
        return *horner(data[0], s), horner(data[1], s)[0]

    def visit(tlo, thi, ylo, yhi, dt, dx):
        nonlocal visits, resolved, failed, max_t, max_x, margin
        visits += 1
        max_t, max_x = max(dt, max_t), max(dx, max_x)
        s, y = (tlo+thi)/2, (ylo+yhi)/2
        ht, hx = (thi-tlo)/32, (yhi-ylo)*4
        u, speed, den, response = tick(s)
        vt = evaluate(speed, den, y, side, 0)
        if part == -1:
            xt = evaluate(speed, den, y, side, 1)
            xx = evaluate(u, den, y, side, 2)
            xxx = evaluate(u, den, y, side, 3)
            time = -R(vt[0], vt[2])-R(3, 10)
            mixed = R(xt[1], xt[2])
            centers = [time, min(-mixed, R(3, 50)+mixed),
                       -R(xx[0], xx[2]), R(xxx[1], xxx[2])]
            error = [f+e/4, g2+f/4, g2, g3]
            orders = [(1, 0), (1, 1), (0, 2), (0, 3)]
            gap = min(c-d-p[a, b]-r[a, b]-w[a+1, b]*ht-w[a, b+1]*hx
                      for c, d, (a, b) in zip(centers, error, orders))
        else:
            field = evaluate(u, den, y, side, 0)
            vx = evaluate(u, den, y, side, 1)
            dv = evaluate(response, 2*den, y, side, 0)
            radius = (e+r[0, 0]+ht*p[1, 0]+hx*p[0, 1]+ht*hx*w[1, 1]
                      +(ht**2*w[2, 0]+hx**2*w[0, 2])/2)
            gap = max((abs(field[i])-abs(vt[i])*ht-abs(vx[i])*hx/4-abs(dv[i])*R(1, 2))
                      /field[2] for i in (0, 1))-radius
        if gap > 0:
            resolved += 1
            small = floor(gap*S)
            margin = small if margin is None else min(margin, small)
        elif dt == dx == 22:
            failed += 1
        elif dx < 22 and (dt == 22 or hx > ht):
            visit(tlo, thi, ylo, y, dt, dx+1)
            visit(tlo, thi, y, yhi, dt, dx+1)
        else:
            visit(tlo, s, ylo, yhi, dt+1, dx)
            visit(s, thi, ylo, yhi, dt+1, dx)

    if part == 0:
        visit(R(0), R(1), R(0), R(1), 0, 0)
    elif part == -1:
        visit(R(0), R(1, 2), R(0), R(1, 64), 1, 6)
    elif part == 7:
        visit(R(1, 2), R(1), R(0), R(1), 1, 0)
    else:
        visit(R(0), R(1, 2), R(1, 2**part), R(2, 2**part), 1, part)
    fields = "visited resolved failed t_depth y_depth margin80".split()
    expected = [visits, resolved, failed, max_t, max_x, margin]
    assert [int(record[k]) for k in fields] == expected, (record, expected)
    tick.cache_clear()


def read_inputs(test):
    source = CHECK["resource"]("bounds246.csv", "246-critical", "bounds.csv")
    with source.open(newline="") as stream:
        bounds = {r["name"]: [R(int(r[k]), S) for k in ("lo80", "hi80")]
                  for r in csv.DictReader(stream)}
    low, high = bounds["b_star"]
    assert low < high and bounds["s_left"][0] > 0 > bounds["s_right"][1]
    assert min(bounds[k][0] for k in ("A", "B")) > 0
    assert max(bounds[k][1] for k in ("v", "D", "H")) < 0
    t0 = R(439213549, 10**8)
    assert R(35, 8) < t0-R(1, 2**20) < t0+R(1, 2**20) < R(141, 32)
    k = ((low+high)*2**48)//2
    mid = R(k+((low+high)*2**48 >= 2*k+1), 2**48)
    center = R(round(R(11722992, 10**7)*2**40), 2**40)
    mu = R(1, 8192)
    assert mid-D < low-mu and high+mu < mid+D
    test("span", mid-D, mid+D, True)
    guard = D/16384
    assert center-R(1, 2**26) < mid-guard < low < high < mid+guard < center+R(1, 2**26)
    test("local", mid-guard, mid+guard, True)
    return mid, ((low+mu-mid)/D, (high+mu-mid)/D)


def at(rows, t, y, scale, dx):
    values, _, den = horner(rows, 16*t-70)
    real, imag, denom = CHECK["evaluate"](values, den*scale, y, False, dx)
    return R(real, denom), R(imag, denom)


def event(test, data, r, state, alpha):
    full = data is not None
    y0, y1, _, f0, f1, *_ = state
    center = R(439213549, 10**8)
    raw = []
    for key, index, order in (("w", 0, 0), ("p", 1, 0), ("wx", 0, 1), ("px", 1, 1)):
        point = at(data[index], center, R(0), index+1, order)[order] if full else None
        raw.append(test(key, point))
    w, p, wx, px = raw
    a, b = abs(w)+5*y0, abs(p)+r[0]+5*y1
    c, d = abs(wx)+f0, r[1]+f1
    for key, v in zip(("r0", "r1", "s0", "s1"), (a, b, c, d)):
        test(key, v)
    time = min(center-R(35, 8), R(141, 32)-center)*R(3, 10)-a-b
    slope = -px-d-b/5-(c+a/5)*16384
    test("time_margin", time, time, time > 0)
    test("slope_margin", slope, slope, slope > 0)
    assert min(time, slope) > 0
    assert 0 < alpha[0] <= alpha[1] < 1
    points = [(R(0), R(439184, 100000), R(439185, 100000)),
              (R(3, 400), R(43895, 10000), R(43898, 10000)),
              (R(9, 1000), R(43885, 10000), R(43888, 10000))]
    all_ok = True
    for i, (y, early, late) in enumerate(points):
        for j, t in enumerate((early, late)):
            for k in (0, 1):
                if k and (i, j) not in ((1, 0), (2, 1)):
                    continue
                key = f"gap{i}_{j}_{k}"
                values = []
                for n, label in enumerate("wpr"):
                    center = at(data[n], t, y, 1 if n == 0 else 2, 0)[k] if full else None
                    values.append(test(key+label, center))
                u, v, z = values
                err = 5*(y0+y1)
                linear, quadratic = [v*s for s in alpha], [z*s*s for s in alpha]
                low = u+min(linear)+min(quadratic)-err
                high = u+max(linear)+max(quadratic)+err
                good = low > 0 if (k, j) in ((0, 0), (1, 1)) else high < 0
                test(key, low, high, good)
                all_ok &= good
    shortest = points[0][1]-points[1][2]
    longest = points[0][2]-points[2][1]
    test("gap", shortest, longest, all_ok and R(2, 1000) < shortest < longest < R(34, 10000))


def terminal(test, data, final, state, failure):
    test("linear_failure", failure, failure, bool(failure))
    z = sum(state[:2])
    for i, label in enumerate("pr", 1):
        total = None
        if data is not None:
            u, v, den = horner(data[i], R(1))
            total = sum((dv+R(a, 4))**2+R(k*k+36, 16)*a*a
                        for k, (a, dv) in enumerate(zip(u, v), -128))/(2*den)**2
        square = test(label+"_square", total)
        assert square >= 0
        norm = R(isqrt(ceil(square*S*S)-1)+1, S) if square else R(0)
        z += test(label+"_norm", norm)
    scaled = test("J_scaled", None if final is None else final[0])
    root = test("root80", None if final is None else final[1])
    assert root.denominator == 1 and (root-1)**2 < scaled/(16*S*S) <= root*root
    assert 1+R(1, 36)+R(50, 9) < 9
    assert (5-R(5, 100))**2 > 4*6
    test("Z", z, z, z < R(1, 100))
    energy = R(88, 7)*(root/S+3*z)**2
    test("energy", R(0), energy, energy < R(939, 1000))
    assert z < R(1, 100) and energy < R(939, 1000)
    return energy


def verify(full, details):
    tests, misses = {}, []
    for row in table("tests", "name lo hi passed"):
        name = row["name"]
        assert name not in tests
        tests[name] = R(row["lo"]), R(row["hi"]), row["passed"]

    def test(key, lo, hi=None, ok=None):
        a, b, status = tests.pop(key)
        assert a <= b
        if lo is None:
            assert not full and a == b
        else:
            assert a == lo and b == (lo if hi is None else hi), key
        assert status == ("" if ok is None else str(int(ok))), key
        if status == "0":
            misses.append(key)
        if details and status:
            print("253", key, float(a), float(b), status, flush=True)
        return a

    center, alpha = read_inputs(test)
    if full:
        series = trajectories(center)
    steps = table("steps", "step upper lower I0 Im Ip W0 W1 W2 P0 P1 P2 R0 R1 R2 "
                  "M0 N0 N1 N2 Y0 Y1 stress f0 f1 g2 g3")
    boxes = table("boxes", "step chart part visited resolved failed t_depth y_depth margin80")
    state = (R(0),)*7
    data = None
    failure = excluded = patch = missing = 0
    for j in range(1, 209):
        line = next(steps)
        assert int(line["step"]) == j
        raw = tuple(int(line[k]) for k in "upper lower I0 Im Ip".split())
        m = [[R(line[f"{key}{t}"]) for t in range(3)] for key in "WPR"]
        mid = R(line["M0"])
        if full:
            data, bounds, norms, expected_mid = next(series)
            assert bounds == raw and mid == expected_mid
            assert m == [[q[0, t] for t in range(3)] for q in norms]
        state, failed = advance(line, j, state, raw, m, mid)
        if failed:
            failure = j
        if j == 71:
            event(test, data, m[2], state, alpha)
        for side in (0, 1):
            for part in CHECK["parts"](j, side):
                box = next(boxes)
                assert (j, side, part) == tuple(int(box[k]) for k in ("step", "chart", "part"))
                a, b, c = [int(box[k]) for k in ("visited", "resolved", "failed")]
                assert a == 2*(b+c)-1 and min(a, b, c) >= 0
                assert 0 <= int(box["t_depth"]) <= 22 and 0 <= int(box["y_depth"]) <= 22
                assert int(box["margin80"]) >= 0
                missing += c
                if part == -1:
                    patch += b
                else:
                    excluded += b
                if full:
                    audit_box(box, data, norms, state)
        if details and j % 16 == 0:
            print("253 verified through time", j//16, flush=True)
    assert next(steps, None) is None and next(boxes, None) is None
    energy = terminal(test, data, next(series) if full else None, state, failure)
    assert not tests, list(tests)
    print("253", "full replay" if full else "conditional on polynomial and box summaries",
          "excluded", excluded, "patch", patch, "unresolved", missing,
          "energy", float(energy), "misses", misses, "requires 246", flush=True)
    assert not missing and patch > 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    flags = argparse.ArgumentParser()
    flags.add_argument("--replay", action="store_true")
    flags.add_argument("--details", action="store_true")
    args = flags.parse_args()
    verify(args.replay, args.details)
