"""Independent stability bounds and bivariate tangent residual replay."""
import argparse
import csv
from fractions import Fraction as R
from math import ceil, isqrt, lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parent
Q, GRID, N = 2**80, 2**128, lcm(*range(1, 50))
DENOM = 256*Q**3*N
SIN, COS = "sin", "cos"
CASE = [32, 36, 40, 44]


def table(name):
    filename = ROOT/(name+".csv")
    if name in ("steps", "attempts", "nodes", "boxes") and not filename.exists():
        sub = "156-persist" if name in ("steps", "attempts") else "183-slips"
        filename = ROOT.parent/sub/filename.name
    csv.field_size_limit(10**6)
    with filename.open(newline="") as source:
        return list(csv.DictReader(source))


def match(record, **values):
    for key, v in values.items():
        assert R(record[key]) == v, (key, record[key], v)


def rows(record, k):
    a = list(map(int, record["coefficients"].split()))
    width = 2*k+1
    assert len(a) == 17*width
    return [a[j*width:(j+1)*width] for j in range(17)]


def packed(data, size, reverse):
    # Zero-pad each time coefficient so a triple product fits in one stride.
    def stream(polarity):
        digits = bytearray()
        for coeff in data:
            for v in reversed(coeff) if reverse else coeff:
                digits.extend(max(polarity*v, 0).to_bytes(size, "little"))
            digits.extend(bytes((673-len(coeff))*size))
        return int.from_bytes(digits, "little")
    return stream(1)-stream(-1)


def residual(w, x, cos):
    peak = max(abs(v) for row in w+x for v in row)
    cap = 3*peak**3*(257*17)**2
    size = (cap.bit_length()+8)//8
    half = 1 << (8*size-1)
    assert peak and half > cap
    u = packed(w, size, False)
    uc = packed(w, size, True)
    b = packed(x, size, False)
    bc = packed(x, size, True)
    triple = u*(2*uc*b+(-1 if cos else 1)*u*bc)

    stride = 673
    count = 49*stride
    bias = int.from_bytes(half.to_bytes(size, "little")*count, "little")
    digits = (triple+bias).to_bytes(size*count, "little")
    err = [16*(int.from_bytes(digits[i:i+size], "little")-half)
           for i in range(0, size*count, size)]
    for j in range(17):
        for mode, v in enumerate(x[j], -80):
            index = j*stride+mode+336
            a = v*Q**2
            err[index] += a*(mode**2-16)
            if j:
                err[index-stride] += 128*j*a
            if j >= 2:
                err[index-2*stride] += 4096*j*(j-1)*a
    # Ties in the chosen coefficient are rounded up.
    for j in range(15):
        factor = 4096*Q**2*(j+1)*(j+2)
        start = j*stride+256
        assert all(-factor < 2*r <= factor for r in err[start:start+161])
    norm = R(0)
    for j in range(49):
        val = sum(v*v for v in err[j*stride:(j+1)*stride])
        m = isqrt(val)
        norm += R(m+int(m*m < val), j+1)
    return norm*N


def tangent(steps, replay):
    records = table("tangent")
    assert len(records) == 156
    final, moment = {}, {}
    for direction in (SIN, COS):
        data = [r for r in records if r["input"] == direction]
        assert [int(r["step"]) for r in data] == list(range(1, 79))
        value = [0]*161
        velocity = [0]*161
        velocity[79] = ((-1 if direction == SIN else 1)*Q)//32
        velocity[81] = Q//32
        integrals = []
        for i, record in enumerate(data):
            field = rows(record, 80)
            assert field[:2] == [value, velocity]
            value = [sum(a) for a in zip(*field)]
            velocity = [sum(k*y for k, y in enumerate(a)) for a in zip(*field)]
            norm = sum(abs(v) for line in field for v in line)
            assert norm == int(record["total"])
            src = int(record["integral"])
            assert src >= 0
            if replay:
                assert residual(rows(steps[i], 128), field, direction == COS) == src
                if i % 10 == 9:
                    print("189 independent replay", direction, i+1, flush=True)
            integrals.append((R(src, DENOM), R(norm, Q)))
        start = R(48707084490, 10**10)*16-77
        center = 0
        slope = 0
        for k in range(16, -1, -1):
            center = center*start+sum(field[k])
            slope += 16*k*sum(map(abs, field[k]))
        final[direction] = center/Q, R(slope, Q)
        moment[direction] = integrals
    return final, moment


def weight(row):
    u, v = R(int(row["upper"]), Q**2), R(int(row["lower"]), Q**2)
    assert 0 <= v <= u <= 36
    bound = max(R(53, 16)-v+R(1, 64), 3*(u+R(1, 64))-R(53, 16))
    rate = max(0, bound/3-R(1, 4))
    assert rate < 128
    return ((128+rate)/(128-rate))**4


def check_strip(profile, w, nodes, margin, factors, sources):
    p = int(profile["power"])
    delta = R(1, 2**p)
    y = delta
    errors = []
    for a, b in zip(factors, sources, strict=True):
        y = R(ceil(GRID*a*(y+b)), GRID)
        if y >= R(1, 4096):
            break
        errors.append(5*y)
    complete = len(errors) == 208
    local = complete and all(errors[i-1] < m for i, m in margin)
    coarse = complete and max(errors) < min(m for _, m in margin)
    match(profile, steps=len(errors), Y=y, boxes=int(local), uniform=int(coarse))
    if len(errors) < 78:
        match(profile, passed=0)
        return None

    e = errors[77]
    d = delta+R(2385, 4)*e+R(728, 10**15)
    vt = -R(nodes["strip_time_max"]["lower"])
    sx = R(nodes["strip_angle_min"]["upper"])/4
    dtt, dxt, dxx = 0, 0, 0
    for i, line in enumerate(w):
        for m, coeff in enumerate(line, -128):
            dtt += i*(i-1)*abs(coeff)*256
            dxt += i*abs(coeff*m)*4
            dxx += m**2*abs(coeff)
    dtt, dxt, dxx = R(dtt, Q), R(dxt, Q), R(dxx, 16*Q)
    limit = R(1, 32)
    f = d+dxt*limit
    a, b, c = vt-f, sx-d, dxx*limit+d
    real = min(R(sum(w[0]), Q), R(-sum(sum(line) for line in w), Q))-dxx*limit**2/2-e
    imag = 4*sx/129-e
    x = e/sx
    t = (e+R(13, 10**14)+dxx*x**2/2)/vt
    initial = max(abs(R(nodes[key][side])-R(center, 10**6))
                  for key, center in [("velocity", -377314), ("slope", 120194)]
                  for side in ["lower", "upper"])
    change = initial+2*(d+R(1, 10**10))+(dxt+dxx)*x+(dtt+dxt)*t
    ok = local and a > 0 and b > 0 and a*b > c*f and real > 0 and imag > 0
    match(profile, E=e, D=d, A=a, B=b, C=c, F=f, X=x, T=t,
          r=change, real=real, imag=imag, passed=int(ok))
    if ok and change < R(1, 9):
        return change, errors
    return None


def compare_shifts(p, prior, factors, end, integrals, rows, controls):
    assert {r["input"] for r in rows} == {SIN, COS} and len(rows) == 2
    if prior is None:
        assert not controls and all(r["passed"] == "0" for r in rows)
        return False
    change, errors = prior
    shifts, bounds = {}, {}
    for row in rows:
        which = row["input"]
        y = R(0)
        for i, (res, mass) in enumerate(integrals[which]):
            y = R(ceil((y+res+R(21, 8)*errors[i]*mass)*factors[i]*GRID), GRID)
        value, deriv = end[which]
        point = 5*y+R(deriv, 5*10**9)
        if which == SIN:
            center = value*10**6/377314
            target = R(-2212, 1000)
        else:
            center = -value*10**6/120194
            target = R(-345, 1000)
        bound = (point+change*abs(center))/(R(1, 9)-change)
        mismatch = bound+abs(target-center)
        match(row, power=p, value=value, derivative=deriv, Y=y, error=point, r=change,
              center=center, radius=bound, deviation=mismatch, passed=int(mismatch < R(1, 100)))
        shifts[which], bounds[which] = center, bound

    half = R(1, 2)
    assert len(controls) == 5 and {(R(v["a"]), R(v["b"])) for v in controls} == {
        (1, 0), (0, 1), (0, -1), (half, half), (half, -half)}
    for row in controls:
        a, b = R(row["a"]), R(row["b"])
        interval = abs(a)*bounds[SIN]+abs(b)*bounds[COS]
        t, x = a*shifts[SIN], b*shifts[COS]
        lim = interval if b else 0
        good_t = a == 0 or t+interval < 0
        good_x = b == 0 or (x+lim < 0 if b > 0 else x-lim > 0)
        match(row, power=p, t_min=t-interval, t_max=t+interval,
              x_min=x-lim, x_max=x+lim, signs=int(good_t and good_x))
    return all(row["passed"] == "1" for row in rows)


def run(replay, detail):
    ref, = [r for r in table("attempts") if r["id"] == "2" and r["input"] == "exact"]
    assert ref["step"] == "208" and ref["status"] == "permanent"
    steps = [r for r in table("steps") if r["id"] == "2"]
    assert [int(r["step"]) for r in steps] == list(range(1, 209))
    assert steps[-1]["Y128"] == ref["Y128"]
    boxes = table("boxes")
    assert len(boxes) == 416 and all(int(r["unresolved"]) == 0 for r in boxes)
    assert {(int(r["step"]), int(r["chart"])) for r in boxes} == {
        (s, c) for s in range(1, 209) for c in [0, 1]}
    margins = [(int(r["step"]), R(int(r["margin80"]), Q)) for r in boxes]
    nodes = {r["test"]: r for r in table("nodes")}
    assert all(int(v["passed"]) == 1 for v in nodes.values())
    factors = [weight(step) for step in steps]
    sources = [R(int(step["integral"]), DENOM) for step in steps]
    end, integrals = tangent(steps, replay)
    profiles = table("stability")
    assert [int(r["power"]) for r in profiles] == list(range(28, 45))
    shifts, controls = table("shifts"), table("controls")
    assert len(shifts) == 8 and all(int(r["power"]) in CASE for r in controls)
    ok = []
    for profile in profiles:
        p = int(profile["power"])
        observed = check_strip(profile, rows(steps[77], 128), nodes, margins, factors, sources)
        if p in CASE:
            which = [r for r in shifts if int(r["power"]) == p]
            cases = [r for r in controls if int(r["power"]) == p]
            if compare_shifts(p, observed, factors, end, integrals, which, cases):
                ok.append(p)
            if detail and observed is not None:
                for r in which:
                    print("189 direction", p, r["input"], float(R(r["center"])), float(R(r["radius"])))
    accepted = [int(r["power"]) for r in profiles if r["passed"] == "1"]
    print("189 stability", accepted, "displacement", ok)
    print("189 verified", "all residuals" if replay else "conditional on stored residuals")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    run(args.replay, args.details)
