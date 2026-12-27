"""One midpoint candidate and its error bounds on the full past interval."""
import csv
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
if not (HERE/"weights.py").is_file():
    sys.path.insert(0, str(HERE.parent/"429-weights"))
import weights as base


lib = base.lib
S, R, CUT = 2**160, F(1, 2**80), 5*2**96
M, J = 224, 20
MODES = range(-M, M+1)
LIMITS = ((F(".02"), F("3.4")), (F("1e-9"), F("1e-4")))
MISSES = []


def test(label, result):
    if not result:
        MISSES.append(label)


def parameters(slow, gap):
    ll, lh = F(".46645"), F(".46646")
    gl, gh = F("1.72e-7"), F("1.73e-7")
    l, g = F(slow, S), F(gap, S)
    assert ll < l-20*R < l+g+20*R < lh and l > F(".46")
    assert gl < g-40*R < g+40*R < gh and g < F("2e-7")
    h = 8*sum(F(1, i*3**i) for i in range(1, 49, 2))
    tail = F(9, 49*3**49)
    assert F("2.77") < h < h+tail < F("2.78") and tail < F("1e-24")
    x = g*h/l
    assert 0 < x < F("2e-6")
    c = sum((-x)**i/factorial(i) for i in range(5))
    rate = F(".46")
    error = 120*R/rate+F("2e-7")*(F("1e-24")/rate+60*R/rate**2)
    assert error+F("2e-6")**5/120 < F("3e-22")

    # Error from the exact constant and linear coefficients, then time rates.
    assert 40*F("2.1e-22") == F("8.4e-21")
    change = (3*F("8.4e-21")+8*F("3e-22"))/32
    assert R+change+F(449, S) < F("9e-22")
    assert F("1e-21")+change+F(449*28, S) < F("2e-21")
    hmax = F(".17")
    assert 1+hmax+F("9e-22") < F("1.18")
    assert 20*F(".48")+4*F("2e-7") < 10
    assert (20*20+4*40)*F("20.5") < 12000
    assert 3*(1+R)*hmax**2+hmax**3 < F(".1")
    assert sum(F(3**i, factorial(i)) for i in range(9)) > 20
    assert (3/ll)**3 < 14*20
    d = F("1.3e-20")
    assert (F("1e-23")+3*F("1.18")**2*F("9e-22")+12000*R*hmax
            +F(".1")*14*gh**3 < d)
    mu = F(9, 8)
    assert 1/(48*mu**2)+1/mu < 1
    assert 3*(F("1.18")+F(1, 256))**2 < 2*(mu**2+F(17, 16))
    growth = (mu**2+F(17, 16))/(2*mu)-F(1, 4)
    assert growth == F(113, 144) and 0 < 8/(2*ll-growth) < 55
    assert 55*d < F(1, 256) and 2*ll+F(1, 4) > 1
    assert (8*55+1)*d+55*d/4 < F("1e-17")
    assert hmax+F("9e-22")+55*d < F(".18")
    assert F("1e-21")+F("2e-21")+560*R*hmax < F("4e-21")
    assert F(5, 4)**2+1+mu**2 < 4
    assert 55*d+16*F("4e-21") < F("1e-18")
    assert 441*d+3*F("4e-21") < F("1e-17")
    assert R+F("4e-21")+(441+F(55, 4))*d < F("2e-17")

    # Compare each signed leading term with the scaled nonlinear remainder.
    a1, a2 = F("4e-7"), F("64e-14")
    assert gh/ll < a1 and (2*gh/ll)**2 < a2
    for site, (t0, t1) in enumerate(LIMITS):
        size = t0+a1*t1+a2*F("3.4")
        value = size/2+F("1e-17")
        speed = F(".48")*size+gh*(t1/2+2*a1*hmax)+F("1e-17")
        if not site:
            assert value < F(".011") and speed < F(".010") < F(".014") < ll/32
        else:
            e = F("6e-10")
            assert max(value, speed) < e
            lo, hi = F("1e-6"), F("1.05e-6")
            assert lo < gl*F("2.77")/lh < gh*F("2.78")/ll < hi
            assert F("3e-8")+e < (lo-hi**2/2)/32 < hi/32 < F("3.4e-8")-e
            assert F("8e-9")+e < (ll*(lo-hi**2/2)-gh)/32 < (lh*hi-gl)/32 < F("1.1e-8")-e
    return c


def mode_bounds(op, pc, pb):
    for p, name, folder in ((pc, "shared.csv", "427-drift"), (pb, "modes.csv", "402-branch")):
        source = base.HERE/name
        if not source.is_file():
            source = base.HERE.parent/folder/name
        with source.open(encoding="ascii", newline="") as stream:
            rows = csv.reader(stream)
            next(rows)
            v = int(next(rows)[-2])
        # The same full convolution formula works on both parities.
        defect = lib.norm(op.odd_residual(p, v))
        value = 8*(F(defect, S**3)+29*R*F(lib.norm(p), S))
        test((name, "mode"), value <= F("2.1e-22"))


def verify(path, slow, gap):
    rows = path.rows
    test("H", sum(lib.norm(v) for (j, k), v in rows.items() if j)*100 < 17*S)
    for site, limits in enumerate(LIMITS):
        for k, bound in enumerate(limits):
            total = 0
            for j in range(2, J+1):
                center = sum((1-2*(m*site % 2))*x for m, x in zip(MODES, rows[j, k]))
                total += j*abs(center)
            test((site, "T", k), total < S*bound)
    total = 0
    for j in range(2, 3*J+1):
        for k in range(3):
            diag, alpha, beta = base.times(j, k, slow, gap)
            body = path.force(j, k, alpha, beta)
            if j <= J:
                for m, x in zip(MODES, rows[j, k]):
                    body[3*M+m] += (diag+(m*m-64)*(S*S//64))*x
            total += lib.norm(body)
    test("residual", total*10**23 < S**3)
    print("440 residual upper in 1e-30", -(-total*10**30//S**3), flush=True)


def handoff(rows, slow, gap):
    cut = []
    field = slope = velocity = 0
    for i, m in enumerate(MODES):
        f = sum(rows[j, 0][i] for j in range(J+1))
        g = sum(j*slow*rows[j, 0][i]+gap*rows[j, 1][i] for j in range(J+1))
        x = y = 0
        if abs(m) <= 192:
            x = lib.nearest(CUT*f, S)
            y = lib.nearest(CUT*g, 8*S*S)
            test(("cut", m), max(abs(x), abs(y)) <= 2*CUT)
            cut.append((0, m, x, y))
        err = abs(S*x-CUT*f)
        field += err
        slope += abs(m)*err
        velocity += abs(8*S*S*y-CUT*g)
    test("field truncation", field*10**21 <= CUT*S)
    test("slope truncation", slope*10**21 <= 8*CUT*S)
    test("speed truncation", velocity*10**21 <= CUT*S*S)
    e = F("2e-17")
    for site in range(2):
        u = F(sum((1-2*(m*site % 2))*x for _, m, x, _ in cut), CUT)
        b = F(8*sum((1-2*(m*site % 2))*y for _, m, _, y in cut), CUT)
        if site:
            diff = u-F(sum(rows[0, 0]), S)
            test("second displacement", F("3e-8")+e < diff < F("3.4e-8")-e)
            test("second speed", F("8e-9")+e < b < F("1.1e-8")-e)
        else:
            test("first field", F(".24")+e < u < F(".28")-e)
            test("first speed", b > F(".02")+e)
    return cut


def save(name, header, data, size):
    assert len(data) == size
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        for row in data:
            assert len(row) == len(header.split()) and all(type(x) is int for x in row)
            writer.writerow(row)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert (base.S, base.M, base.J, base.GRID) == (S, M, J, CUT)
    base.packing()
    q, pc, pb, slow, gap = base.inputs()
    op = lib.Operator(q)
    mode_bounds(op, pc, pb)
    c = parameters(slow, gap)
    path = base.Curve(base.seed(q, pc, pb, c, F(1, 2)))
    print("440 solving for half weight", flush=True)
    with redirect_stdout(StringIO()):  # The old progress lines refer to two cases.
        base.build([path], op, slow, gap)
    verify(path, slow, gap)
    data = [(0, j, k, m, x) for j in range(2, J+1) for k in range(3)
            for m, x in zip(MODES, path.rows[j, k])]
    cut = handoff(path.rows, slow, gap)
    save("shape.csv", "case j k m u", data, 25593)
    save("handoff.csv", "case m field step_velocity", cut, 385)
    print("440 midpoint misses", MISSES)


if __name__ == "__main__":
    main()
