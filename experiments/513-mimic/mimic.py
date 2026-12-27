"""513. Fourier certificates for paired readings at a range of marks."""
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
PROFILES = (
    (1000000000000,),
    (
        701299156441, -98409934564, -203368032623, 12918530167, 39748831701, -3575397143, 1908375305,
        -596380289, -3819816575, 1746653295, 466340190, -322322591, 13957759, -132421698,
        136580519, -29835243, 165222136, -136131481, -72479012, 102248659, -63464752,
        78137613, -14665570, -33892491, 628673, 5446422, 8462259, -1152290,
        1984141, -7393194, -3066373, 12762533, -6529693, -335429, 977329,
        -5195624, 5290585, 1087342, -1058471, -844106, -1307605, 1613604,
        -1059809, 3008324, -2989442, -622713, -1364172, -2312356, -385372,
        -1669786, 752035, -115927, 2311809, 652363, 1199334, 241536,
    ),
    (
        711199808971, -83059482300, -200964715750, 8775079465, 39103466396, -4094065676, 857105184,
        -392540584, -3808318814, 1679672316, 750095048, -336104965, -18232569, -181030260,
        114313041, -30728288, 175606821, -101415870, -86510158, 92477142, -45277637,
        48470569, 5485113, -39509482, -2267203, 11990933, 5598291, 581494,
        -2467924, -6240484, -1400378, 13965146, 2660482, -2318082, 1173169,
        -4226014, 884461, 5133322, -1577256, 916845, -525410, 997718,
        417835, 822157, -807291, -1174556, 570811, 337406, 290370,
        58259, -564979, -417100, 589142, 478727, 598391, 365485,
    ),
    (
        704337490509, -93822492812, -203777335573, 9696428555, 37608046949, -5287079063, 916979169,
        -675253840, -3593450198, 1927005547, 616635574, -300643598, -80819329, -146719769,
        90838559, -17184815, 178681953, -127062193, -42697823, 68477588, -35177454,
        35820413, 5841689, -40117939, 7386735, 11074090, 1815549, 472328,
        -3776786, -4992243, 57191, 12985449, 686222, -251691, 2285621,
        -4457294, 1165692, 1754702, -2261665, 456694, 274254, 770032,
        543279, 204426, -1419664, -1685273, -443151, -778734, -55687,
        66621, -209066, -117102, 301717, -71238, 238666, 14090,
    ),
)


def load_bounds():
    src = HERE.parent/"505-overlap"/"overlap.py"
    spec = spec_from_file_location("driver505", src if src.exists() else HERE/"source505.py")
    module = module_from_spec(spec)
    saved = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = saved
    return module


old = load_bounds()
S, PI = old.S, old.PI
R, FACTOR = Q("2.5"), Q("6.250001")
PAD = Q(1, 10**45)


def cell(x):
    lo = ((x-PAD)*10**9)//1
    assert lo == ((x+PAD)*10**9)//1, "rounding open"
    return lo


def exp(x):
    assert abs(x) < 3
    t, p = (x*S)//1, S
    for j in range(160, 0, -1):
        p = S+t*p//(j*S)
    return Q(p, S)


def sums(a, t):
    u = v = 0
    for j, (z, (c, s)) in enumerate(zip(a, old.harmonics(old.rotation(t), len(a))), 1):
        u += z*s//j
        v += z*c
    return Q(u, S*10**12), Q(v, S*10**12)/R


def point(a, b):
    t = min(b, PI-b)
    u, v = sums(a, t)
    assert u > Q(".15")
    d = t*v/(2*u) if b != PI/2 or len(a) > 1 else Q(0)
    cost = FACTOR*exp(-5*b/4)*(PI*abs(Q(".2")-d)/4+Q("1e-7"))
    return u, v, d, cost


def checks():
    # 505's error guards apply to rotations and floors. Taylor tails
    # for exp on [-3,3] cost less than one unit in the same precision.
    assert 21*3**161*S < factorial(161)
    k = 10**23
    assert (R+Q(1, k))**2 < FACTOR
    assert 22*10**18 < k
    assert Q("1.001")*51*10**13/k+Q("1e-15")+Q(30, k) < Q("1e-7")
    assert 2+PI**2/8+PI/10+PAD < 5
    assert Q(".55")*PI/2+PAD < 1
    assert exp(-Q("4.51")/2)-PAD > Q(".104")
    assert 103*PI/180+PAD < Q("1.8")
    z = Q("3.15")
    assert (Q("1e-18")*z+(z*z/8+Q(".65")*(1+PI*Q(".65")))/k
            < Q("1e-16")*(1-Q(".65")/k))


def small():
    # On (0,pi/4] both t/sin(t) and .2 - .2*t*cot(t) increase.
    a = PROFILES[0]
    left = Q(0)
    for t in (Q(".5"), Q(".65"), PI/4):
        u, v = sums(a, t)
        d = t*v/(2*u)
        assert FACTOR*exp(-5*left/4)*(PI*(Q(".2")-d)/4+Q("1e-7"))+PAD < Q(".1")
        left = t
    assert (1+Q("1e-18"))*t/(2*u*R)+PAD < Q(".223")
    p, q, r, s = [Q(".223")/R**i for i in range(4)]
    assert max(p, p*p+q, p**3+3*p*q+r, p**4+4*p*r+3*q*q+s+6*p*p*q) < Q(".25")


def verify(a, start, end, budget):
    # Reuse 505's full angular certificate with the chosen scaled profile.
    old.CAP, old.A = Q("1.000002"), a
    old.verify_phase()
    n = 1024 if start < end else 1
    assert all(sum(abs(c)*i**j for i, c in enumerate(a, 1)) < h*10**11
               for j, h in enumerate((11, 20, 60)))
    # Bound the second derivatives of 1.000001 U-t/2 and the
    # two signed tests for the sensor cost.
    assert Q("1.000001")*2 < 3
    assert (Q(".112")*10/6*(2+Q("2.5")*Q("1.1")+Q("1.5625")*Q("1.1"))
            +Q("2e-7")+PI/4*(Q(".4")+Q(".8")+Q(".8")*Q("2.4"))) < 5
    assert 5*((end-start)/n)**2/8+PAD < Q("4e-7")
    for j in range(n+1):
        b = start+(end-start)*j/n
        t = min(b, PI-b)
        u, v = sums(a, t)
        assert Q("1.000001")*u-t/2 > Q("4e-7")+PAD
        assert u*(budget*exp(5*b/4)/FACTOR-Q("1e-7"))-PI*abs(u/5-t*v/2)/4 > Q("4e-7")+PAD


def write(name, fields, rows):
    with (HERE/name).open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(fields.split())
        table.writerows(rows)


def main():
    checks()
    small()
    intervals = ((0, 45000, 100000), (45000, 88590, 100000),
                 (90000, 90000, 112000), (90930, 103000, 100000))
    tests, controls, misses = [], [], []
    for i, (a, (lo, hi, budget)) in enumerate(zip(PROFILES, intervals), 1):
        start, end = lo*PI/180000, hi*PI/180000
        if i > 1:
            verify(a, start, end, Q(budget, 10**6))
        u, v, d, w = point(a, end)
        tests.append((i, lo, hi, budget, cell(u), cell(v), cell(d), -cell(-w)))
        if i == 3 and w > Q(".105"):
            misses.append("quarter .105")
    for deg in range(10, 91, 10):
        t = PI*deg/180
        u, _, d, w = point(PROFILES[0], t)
        size = t/(2*u*R)
        assert min(abs(size-Q(".25")), abs(w-Q(".1"))) > PAD
        good = size < Q(".25"), w < Q(".1")
        controls.append((deg, cell(size), 0 if deg == 90 else cell(d), -cell(-w), int(all(good))))
        if good != (deg <= 60, deg <= 50):
            misses.append(("control", deg))
    write("tests.csv", "profile start end b U V D cost", tests)
    write("controls.csv", "degrees derivative D cost passes", controls)
    print("513 certified intervals", tests)
    print("513 missed forecasts or open targets", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
