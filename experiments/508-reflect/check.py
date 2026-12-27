"""508. Check first-peak feasibility and enclose the reflected-marker decision."""
import argparse
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def load_equations():
    original = ROOT.parent/"500-placement"/"check.py"
    file = original if original.exists() else ROOT/"replay500.py"
    spec = spec_from_file_location("wave500_products", file)
    assert spec is not None and spec.loader is not None
    module = module_from_spec(spec)
    saved = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = saved
    return module


s = load_equations()
PI, R = s.PI, s.R
U = PI*R*s.G
G = s.brightness(U/2)*s.brightness(U/2)
UNIT = s.val(1)
BILLION = 10**9
H = 10**35


def margins():
    s.constants()
    k = 4000000
    assert U.inside(4854, 4855) and G.inside(88, 89)
    late_fade = s.brightness(s.val(243)/100)
    assert (late_fade*late_fade).inside(87, 89)
    assert (U-s.T).hi < s.U*Q("1.856")
    assert s.BETA.inside(1199, 1200) and (PI-s.BETA).lo > Q("1.89")*s.U
    assert (1+Q(92, k))**2-1+Q(".045")/10**7 < Q(".00005")
    assert 1/(1-Q(4, k)) < Q("1.001")
    assert Q("5.47")/(1-Q(".25")/k) < Q("5.5")
    assert Q(".82")/(1+Q(".25")/k) > Q(".81")
    assert Q("4.855")+8*Q(1, k) < Q("4.86")
    late = Q(".009")/Q(".22")
    assert late < Q(".041")
    assert Q(".405")-Q(".055")*(1+Q(".405")/k) > late
    assert Q(".405")-Q(".405")**2/(2*k)-Q(".055") > late
    assert 1/(1-Q("2.75")/k) < Q("1.000001")
    assert Q("1.000001")*Q("2.75")**2/2 < 4
    chord = (8+440000*Q("1.000001"))/k+2*late
    assert Q("5.5")+chord < 6
    assert chord+Q("5.5")/(4*k)+Q(".371")*6/k < Q(".194")
    assert Q(".194")+Q(".464")+Q(".35")/k < Q(".659")
    assert 2*Q("1.199")-Q("1.696") > Q(".70")
    assert Q("2.543")/(1-Q(".25")/k) < 3
    assert Q(".75")/2+4+220000*Q("1.000001") < 220010


def wrap(x):
    return x-PI*(x/PI).nearest()


def payment(n, w, main):
    k = s.val(n)/R
    return G*n*(abs(w-main)+s.val(220010)/(k*k))


def reconstruct():
    tests, controls = [], []
    for i in (45, 46, 50, 60, 70):
        n, k, drift = s.data(i)
        assert n > 10**9
        turn = s.BETA/2+7*UNIT/(100*k)
        # Use Fibonacci drift to avoid subtracting two large phases.
        x = [turn-PI-drift, -s.BETA-turn-drift]
        assert x[0].inside(-2543, -2540) and x[1].inside(-1801, -1799)
        main = [x[j]*R/(2*(n+j)) for j in (0, 1)]
        for a in (-1, 1):
            early = s.common(i, a)
            raw = [(s.F*(1+e/(k*k))).floor(H) for e in early]
            spacing, phase = s.observe(k, early)
            low, high, _, _, _ = s.recover(k, early, None)
            assert (low, high) == (n, n+1)
            r = [wrap(PI*phase-drift-j*s.BETA) for j in (0, 1)]
            assert all(abs(v).hi < Q(".751")*s.U for v in r)
            for j in (0, 1):
                s.check_peaks(i, a, j, 3)
                count = n+j
                for c in (-1, 0, 1):
                    w = main[j]+3*c*R/(80*count)
                    assert w.hi < 0
                    price = payment(count, w, main[j])
                    assert price.hi < Q(".009")*s.U
                    t = [wrap(2*spacing*w/R+drift+turn_num*s.BETA) for turn_num in (0, 1)]
                    assert abs(t[j]).inside(523, 677)
                    assert abs(t[1-j]).lo > Q("1.26")*s.U
                    selected = [n+u for u in (0, 1) if abs(t[u]).hi <= Q(".945")*s.U]
                    assert selected == [count]
                    tests.append([i, a, j, c, count, low, high, r[j].floor(BILLION),
                                  t[j].floor(BILLION), t[1-j].floor(BILLION),
                                  (G*(1+w)).floor(H), price.floor(BILLION), count])
            common = sum(main)/2
            assert common.hi < 0
            costs = [payment(n+j, common, main[j]) for j in (0, 1)]
            assert all(price.inside(40, 42) for price in costs)
            controls.append([i, a, n, *raw, (G*(1+common)).floor(H),
                             *(v.floor(BILLION) for v in costs)])
    return tests, controls


def compare(name, header, expected):
    with (ROOT/name).open(newline="") as file:
        table = csv.reader(file)
        assert next(table) == header.split()
        assert [list(map(int, row)) for row in table] == expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    opts = parser.parse_args()
    margins()
    tests, controls = reconstruct()
    assert len(tests) == 60 and len(controls) == 10
    compare("tests.csv", "i a s c N first last r t other b cost answer", tests)
    compare("controls.csv", "i a n h l b cost0 cost1", controls)
    print("508 verified all 60 decisions and 10 ambiguities")
    if opts.details:
        print("Maximum cost in billionths", max(r[-2] for r in tests))
        print("Maximum joint cost in billionths", max(max(r[-2:]) for r in controls))
        print("Minimum wrong-count distance in billionths", min(abs(r[9]) for r in tests))
