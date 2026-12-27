"""Verify both endpoint inputs and the inequalities of the uniform discrete proof."""
import csv
from fractions import Fraction as Q
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def archived(details):
    src = rows("endpoints")
    assert len(src)==2
    for q, item in enumerate(src):
        label, num, key = (("155-stencil", 155, "YM"), ("142-hidden", 142, "127Y"))[q]
        where = ROOT.parent/label/"trials.csv"
        if not where.is_file():
            where = ROOT/("trials%d.csv"%num)
        with where.open(newline="") as f:
            r, = [s for s in csv.DictReader(f) if s["case"]==key]
        assert item["gain"]==str(q) and item["study"]==str(num)
        assert all(item[k]==r[k] for k in item if k not in ("gain", "study"))
        assert int(r["positive"])-int(r["negative"])==int(r["winding"])==q-2
        assert all(int(r[k])==1 for k in ("certified", "direct", "midpoint"))
        assert int(r["ticks"])==6000 and int(r["unresolved"])==0
        cap = Q(r["H"])
        assert Q(r["energy"])+Q(r["error"])==cap<Q(27, 50)
        if details:
            print("q", q, "H <=", float(cap), "turns", q-2)


def pi_bound():
    # x^4(1-x)^4/(1+x²) integrates to 22/7 - pi on [0,1].
    target = [0]*4+[1, -4, 6, -4, 1]
    for j in range(8, 1, -1):
        target[j-2] -= target[j]
    assert target[:2]==[-4, 0]
    assert sum(Q(target[j], j-1) for j in range(2, 9))==Q(22, 7)


def tests():
    tables = []
    def expect(name, left, right):
        tables.append((name, Q(left), Q(right)))
    unit = Q(1, 16)
    dt = Q(1, 40)
    damping = Q(3, 50)
    a = 1-dt**2*(256+Q(1, 2))
    J = Q(39, 50)
    d, w = Q(7, 50), Q(57, 20)
    expect("kinetic", 0, a)
    expect("damping", 2*Q(3, 4000), 2)
    expect("step", J/(50*a), d*d)
    height = (w-d/2)*(w+d/2)-1
    expect("square", 0, height)
    expect("midpoint", 64*J, height**2)
    expect("layers", w+d/2, 3)
    lam = 4-dt**2*(4/unit**2+26)
    expect("pair", 0, lam)
    expect("drag", w*d/(5*lam**2), damping)
    eta = 1-4*dt**2/a
    expect("positive", 0, eta)
    expect("induction", 1+dt**2/(2*a), 26*eta/25)
    position = (1+unit**2/6)*J
    direct = position*(1+4*dt**2)/a
    expect("spatial", direct, Q(233, 250))
    r, root = Q(93, 100), Q(707, 500)
    cost = r*(3-r*r)*root/3
    expect("small", Q(233, 250), 54*(1-r*r)**2)
    expect("radical", root**2, 2)
    expect("travel", Q(233, 250), cost)
    s, k = Q(27, 250), Q(11, 189)
    expect("limit", position, cost-root*s)
    expect("acute", k/16, root*s*s)
    def g(x):
        return x*x*(1-x)*(1023+x)/1024
    expect("cutoff", k*k, g(Q(1, 8)))
    bound = Q(313, 1000)
    expect("gradient", J/8, bound**2)
    stress = J*(Q(1, 216)+bound/32)
    need = stress+k**2/(2*s**2)*(1+k**2/(256*s**4))
    expect("stationary", need, Q(49, 256))
    expect("frequency", k, 1)
    expect("coercivity", 2*k*k, (1-k*k)*(1-k*k/512))
    expect("end", 108*k*k, Q(37, 100))

    # Use one half pulse and reflection symmetry to compute the normalization.
    values = [10*t**3-15*t**4+6*t**5 for t in map(lambda i: Q(2*i+1, 128), range(64))]
    mean = sum(values)/288
    var = sum(z*z for z in values)/288-mean*mean
    assert var>0
    change = Q(11*4003, 5*160000)**2/var
    expect("minimum", 0, min(values))
    expect("maximum", max(values), 1)
    expect("mean_low", 0, mean)
    expect("mean_high", mean, 1)
    expect("launch", change, 1)
    expect("older", change+1, 4)

    def outward(r):
        return (5*(r*r-1)-24000+6)/Q(8006)
    expect("diagonal", Q(13445, 8000), Q(161, 80)**2)
    expect("escape", Q(26, 25), outward(Q(161, 2)))
    center = max(abs(13445-5*v*R*R) for v in (1, 3) for R in (0, 81))
    expect("state", Q(center+2560+7994, 8006), 12)
    expect("energy", 216*81*(4*(40**2+16**2)+81**2+1), 2**28)
    controls = [
        ("larger_checkpoint", 76*direct/75, Q(233, 250)),
        ("smaller_escape", 1, outward(80)),
        ("first_test", k*k, g(s*s)),
        ("clock_ratio", 12, 8)
    ]
    return tables, controls


def clocks(details):
    baseline = 100*3**6000*2**12028
    assert baseline<2**21640
    for n, row in zip((0, 1, 10, 100, 1000, 10000), rows("clocks"), strict=True):
        correct = baseline*3**n < 2**(21640+2*n)
        weaker = baseline*3**n < 2**(21640+n)
        assert correct
        assert list(map(int, row.values()))==[n, 21640+4*n, (baseline*3**n).bit_length()+2*n,
                                              int(correct), 21640+3*n, int(weaker)]
        if details:
            print("n", n, "valid", correct, "weaker", weaker)
    assert not weaker


def verify(details):
    archived(details)
    pi_bound()
    tables, controls = tests()
    for name, values, passed in (("bounds", tables, 1), ("controls", controls, 0)):
        for row, (test, a, b) in zip(rows(name), values, strict=True):
            assert row["test"]==test
            assert [Q(row[k]) for k in ("left", "right", "slack")]==[a, b, b-a]
            assert int(row["passes"])==int(a<b)==passed
    clocks(details)
    print("181 checked both endpoints,", len(tables), "bounds and", len(controls), "controls")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--details" in sys.argv)
