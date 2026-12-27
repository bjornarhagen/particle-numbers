"""Test all-width estimates and prescribed signed zero counts. Run python run.py 192."""
import csv
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
H = F(1, 2**344)
TOL = F(1, 10**6)
S = 2**80
GAINS = [F(n, d) for n, d in [(-1, 1), (0, 1), (1, 4), (2, 5), (21, 50), (1, 2), (1, 1), (2, 1)]]


def load(name):
    size = "156-persist" if name in ("steps", "attempts") else "183-slips"
    src = HERE/(name+".csv")
    if not src.is_file():
        src = HERE.parent/size/src.name
    csv.field_size_limit(2**20)
    with src.open(newline="") as f:
        return list(csv.DictReader(f))


def write(name, fields, data):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(data)


def damping(r):
    if r > 2:
        return F(0), F(1, 7)
    partial = sum(r**j/factorial(j) for j in range(21))
    tail = r**21/factorial(21)/(1-r/22)
    return 1/(partial+tail), 1/partial


def cutoff(z):
    return (F(0), F(0)) if z == 1 else damping(z*z/(1-z*z))


def scales():
    steps = [r for r in load("steps") if r["id"] == "2"]
    assert len(steps) == 208 and int(steps[77]["step"]) == 78
    attempt, = [r for r in load("attempts") if r["input"] == "32" and r["id"] == "2"]
    assert attempt["status"] == "permanent" and attempt["step"] == "208"
    boxes = load("boxes")
    assert len(boxes) == 416 and all(r["unresolved"] == "0" for r in boxes)
    gap = min(F(int(r["margin80"]), S) for r in boxes)
    tests = {r["test"]: r for r in load("nodes")}
    assert all(r["passed"] == "1" for r in tests.values())
    coeff = list(map(int, steps[77]["coefficients"].split()))
    assert len(coeff) == 17*257
    rows = [coeff[i:i+257] for i in range(0, len(coeff), 257)]

    def m(j, k):
        return F(sum(abs(c)*(i if j else 1)*abs(l)**k
                     for i, row in enumerate(rows) for l, c in enumerate(row, -128)), S)
    err1 = F("1e-10")
    start, stop = F(sum(rows[0]), S), F(sum(coeff), S)
    face = m(0, 2)/(2*128**2)+F("1.3e-13")
    tmax = F(tests["strip_time_max"]["upper"])+16*m(1, 1)/128
    xmin = F(tests["strip_angle_min"]["lower"])/4
    checks = [
        ("s_min", F(".120"), F(tests["slope"]["lower"])),
        ("s_max", F(tests["slope"]["upper"]), F(".121")),
        ("d_min", F(".295"), damping(F("4.8707084492")/4)[0]),
        ("d_max", damping(F("4.8707084490")/4)[1], F(".297")),
        ("gap", F("7e-6"), gap),
        ("start", F(".001"), start-face),
        ("stop", stop+face, -F(".001")),
        ("real_t", tmax, -F(".28")),
        ("imag_x", F(".05"), xmin),
        ("xx", m(0, 2)/16 + F("2e-7"), 1),
        ("t", 16*m(1, 0)+err1, 1),
        ("xt", 4*m(1, 1), 1),
        ("e2", 7, sum(F(2**j, factorial(j)) for j in range(6))),
        ("pulse_second", 2*(8+4*4**4+8*3**3+2*2**2), 4096),
        ("rms_coefficient", 4*10**2, 24*5**2),
        ("rms_squared", 25*H, F(1, 2**64)),
        ("force", F(1, 16)+148, 149),
        ("kernel", 149, 13**2),
        ("correction", 149*13*8*3**169, 2**284),
        ("position", 2+2**284*H, 3),
        ("derivative", 149*13*3, 8192),
        ("real_change", 8192+F(3, 4), 8193),
        ("all_other_boxes", 3*H, F("7e-6")),
        ("end_signs", 3*H, F(".001")),
        ("monotone_time", -F(".28")+8193*H, -F(".25")),
        ("time_control", 1+10+8193*H, 12),
        ("scaled_width", 60, 64),
        ("atan", F(1, 129), 2*(F(1, 256)-F(1, 3*256**3))),
        ("inside", 64*H, F(4, 129)),
        ("scaled_time", 4*(64**2//2+2**284), 2**287),
        ("graph_derivative", 4*(64+8192), 2**16),
    ]
    tau = 2**287*H
    error = 64*H+H*tau+2*err1+8192*H+4096*tau+F(10, 4)*H*tau+12*2**16*H
    checks.extend([
        ("separation", (65+tau)*H, 1),
        ("graph_error", error, TOL),
    ])
    return [(k, x, y, int(x < y)) for k, x, y in checks]


def derivative(n, z):
    # Product rule at a simple zero of the rational function p.
    value = F(1)
    for k in range(1, n+1):
        if z*z == k*k:
            # The factor vanishes and has derivative 1/z. The leading z cancels it.
            continue
        value *= F(z*z-k*k, z*z+k*k)
    return value


def intervals(a):
    for j in range(256):
        x, y = F(j, 256), F(j+1, 256)
        upper = cutoff(x)[1]
        lower = cutoff(y)[0]
        values = [a*F(".295")*lower, a*F(".297")*upper]
        lo = F(".120")-max(values)
        hi = F(".121")-min(values)
        bound = lo+2*x*x*min(values)/(1-x*x)**2 if a > 0 else ""
        if lo > TOL:
            label = "positive"
        elif hi < -TOL:
            label = "negative"
        elif a > 0 and bound > TOL:
            label = "increasing"
        else:
            label = "unknown"
        yield "bump", a, x, y, lo, hi, bound, label


def tally(a, ranges):
    labels = [r[-1] for r in ranges]
    if labels == ["positive"]*256:
        return "bump", a, 1, 0, 1, -1, "", ""
    neg, inc, pos = (labels.count(state) for state in ["negative", "increasing", "positive"])
    if (min(neg, inc, pos) > 0 and
            labels == ["negative"]*neg+["increasing"]*inc+["positive"]*pos):
        return "bump", a, 3, 1, 2, -1, ranges[neg][2], ranges[-pos][2]
    return "bump", a, "", "", "", "", "", ""


def run():
    write("scales", "test lower upper passed", scales())
    roots, counts = [], []
    for n in [*range(13), 32]:
        signs = []
        for z in range(-n, n+1):
            slope = derivative(n, z)
            assert slope
            sign = -1 if slope > 0 else 1
            signs.append(sign)
            roots.append(("limit", n, z, z, "", "", slope, sign))
        counts.append(("limit", n, len(signs), signs.count(1), signs.count(-1), sum(signs), "", ""))
    for a in GAINS:
        ranges = list(intervals(a))
        counts.append(tally(a, ranges))
        roots.extend(ranges)
    write("roots", "case parameter left right D_lower D_upper derivative result", roots)
    write("counts", "case parameter total positive negative signed outer_left outer_right", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
