"""528. Verify a shared-gain reader and an adjacent pair of launches."""
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial, isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
PROFILE = (
    633135379002, -196607401330, -211553756159, 35652465565, 33864346113, -5491554860, 4626697985,
    -3234879408, -2100486141, 1997464678, -970820369, -13147835, -152639667, 271615487,
    143473618, 173547875, 126106139, -187388616, 210201878, -122092577, 76581155,
    -23440917, -32212096, 21096841, -14940154, 26416989, -35997480, 26205027,
    -30560998, 22449113, -3751600, 3291983, 396790, 827862, -1089073,
    1950331, -514846, -1473551, 847300, 40345, -50902, 527773,
    -481104, -382204, 531333, -184633, 79289, 117622, -249266,
    85223, 19761, -33406, 2135, 65683, -17910, 78799,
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
R = Q(5, 2)
PAD = Q(1, 10**55)
T = PI*R/2
LIMIT = (T-Q("2.68")+Q("1.5394029")+Q(".1366614"))/4+Q(".110005")
WEIGHT = Q("1.2772585")


def cell(x, digits=9):
    a = ((x-PAD)*10**digits)//1
    assert a == ((x+PAD)*10**digits)//1, "open rounding"
    return a


def root(x):
    return Q(isqrt((x*S*S)//1), S)


def exp(x):
    assert abs(x) < 3
    t, p = (x*S)//1, S
    for j in range(160, 0, -1):
        p = S+t*p//(j*S)
    return Q(p, S)



F = exp(-T/2)


def bound(n, cost, first, last, phase):
    k = n/R
    t = root(k)
    # True maxima within 2/k² of their center envelopes, relative.
    # The additive error converted after gain costs at most the last term.
    for time, budget in [(Q("7.5")/k, first), (Q("6.4")/k+90/t, last)]:
        assert T+time+2/k+PAD < 4
        assert Q("4.01")/t+Q("2.00001")*exp(time/2)/(R*root(R)*F)+PAD < budget
    assert Q("19.8")*PI/(1+Q(".25")/k)-(first+last)/k > Q("19.8")*Q("3.14")
    assert Q("28.32")*PI/(1-Q(".25")/k)+PAD < 90
    assert first/t+(Q(".4")*Q("6.288")+Q(".25")*Q("6.4"))/k+PAD < phase
    assert (Q("21.14")+1/t)**2*(Q("5.62")+Q(".4")*Q("6.288")/k) < 800*PI-PAD
    def err(length):
        return ((first+last)*(1+Q(".25")/k)/(Q("3.14")*length)
                +Q(".25")*(Q("6.4")/k+45/t))
    assert err(Q("19.8"))+PAD < Q(".15")
    spacing = err(Q("21.14"))
    phase += 2*cost/R
    even = Q("5.62")-3*PI/2-LIMIT-phase
    joint = PI/4+WEIGHT/5-LIMIT-phase-WEIGHT*spacing
    assert min(even, joint) > PAD
    return n, int(1000*cost), -cell(-spacing), -((-phase*10**9)//1), cell(even), cell(joint)


def scales():
    assert 21*3**161*S < factorial(161)
    k = Q(4000000)
    assert Q(".14") < F-PAD < F+PAD < Q(".141")
    assert PI/2-T/4-PAD > Q(".58")*(1+Q(".25")/k)
    assert (2*PI+T/4+PAD) < Q("7.5")*(1-Q(".25")/k)
    assert exp(Q(".04")/k)-1+PAD < Q(".041")/k
    assert 2*exp(Q(".04")/k)/(1-2/k**2-8/k)+PAD < Q("2.00001")
    assert Q("4.01")/2000+Q("2.00001")/(Q(".135")*R*root(R))+PAD < Q("3.78")
    assert Q(".08")+Q("3.78")/2000 < Q(".58")
    assert PI/(1+Q(".25")/k)-Q("7.24")/2000-PAD > Q("3.137")
    assert 2*PI/(1-Q(".25")/k)+Q("7.24")/2000+PAD < Q("6.288")
    assert Q("3.137")/2-Q("6.288")**2/(8*k) > Q("1.568")
    assert Q("6.288")/2 < Q("3.145")
    assert (Q("19.8")+Q(1, 2000))**2*Q("3.145") < 400*PI-PAD
    assert Q("28.32")**2*Q("1.568") > 400*PI+PAD
    assert Q("6.288")*(1+Q(".4")/k)+Q("5.62") < 4*PI-PAD
    assert 4/(20*PI*F*R*root(R))+PAD < Q(".15")
    assert R/2*(PI/2-T/4)-PAD > Q(".1")


def wave():
    # The modes are indexed from one and stored in trillionths.
    old.A, old.CAP = PROFILE, Q(1)
    old.verify_phase()
    z = sum(Q(v*(-1)**i, 2*i+1) for i, v in enumerate(PROFILE[::2]))/10**12
    rate = sum(Q(v*(-1)**(i+1), 10**12) for i, v in enumerate(PROFILE[1::2]))/R
    assert Q(".70959") < z < Q(".71")
    assert Q(".093") < rate < Q(".094")
    k = Q(400000000000)
    t = root(k)
    assert 400*PI*(1+Q(".2")/k)/((7*PI/8)*(1-7*PI/(16*k)))+PAD < Q("21.39")**2
    assert Q("21.39")*PI+(7*PI/4+Q(".1"))/t+PAD < 68*(1-Q(".25")/k)
    assert Q("1.25")*(PI/4-z+(Q(".2")-rate)*(7*PI/(4*k)+34/t))*(1+Q(".25")/k)+PAD < Q(".095")
    assert F*(R+1/k)*root(R+1/k)*(Q(".107")*PI*Q("21.39")/4+300/t)+PAD < 1
    assert Q(68**2, 16)+Q("2.01") < 300
    assert PI/4-2*Q(".1")/R > Q(".5")
    return z, rate


def example(limit, z, rate):
    a, n = 0, 1
    while n <= limit or n % 2:
        a, n = n, n+a
    assert n+a > n+1
    k = n/R
    x = 7*PI/(4*(k+Q(".2")))
    b = F*exp(-x/2)
    square = 400*PI/(1-b/F)
    m = isqrt(square//1)
    assert m*m+PAD < square < (m+1)**2-PAD
    d = PI*m/(k+Q(".2"))
    g = PI/4-z+(Q(".2")-rate)*(x+d/2)
    gain = max((n+s)*g/(2*((n+s)/R+(-1)**s*rate)) for s in (0, 1))
    cost = F*(R+1/k)*root(R+1/k)*((Q(".2")-rate)*PI*m/4+300)/root(k)
    assert gain+PAD < Q(".095") and cost+PAD < 1
    return n, m, cell(b, 40), cell(b*exp(-d/2), 40), cell(z), cell(rate), -cell(-gain), -cell(-cost)


def write(name, fields, rows):
    with (HERE/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)
    print("528", name, rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    scales()
    tests = [bound(10**7, Q(".06"), Q("3.62"), Q("3.70"), Q(".002")),
             bound(10**10, Q(".075"), Q("3.61"), Q("3.62"), Q(".000060"))]
    z, rate = wave()
    controls = [example(10**p, z, rate) for p in (12, 14, 16)]
    write("tests.csv", "n c spacing phase even joint", tests)
    write("controls.csv", "n m b bprime Z D gain cost", controls)
    print("528 targets still open", [".090 obstruction"] if controls[0][-2] > 90000000 else [])
