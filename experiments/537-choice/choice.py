"""537. Choose an unchanged pair whose own two heights convey the bin parity."""
from decimal import Decimal as D
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def load():
    source = HERE.parent/"531-pilot"/"pilot.py"
    spec = spec_from_file_location("pilot531", source if source.exists() else HERE/"source531.py")
    module = module_from_spec(spec)
    saved = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = saved
    return module


p = load()
p.HERE = HERE
PI, F, R = p.PI, p.F, p.R
cut, positive = p.cut, p.positive


def margins():
    k = D(4*10**6)
    assert D(".139998")/D("3.15")-1/k > D(".044")
    assert D("6.3")/k < D(".000002")
    # Reapply the log, spacing and phase bounds at each of the three starts.
    delta = D(".25")/k
    noise = D("3.78")/k.sqrt()
    eta = noise/k
    assert PI/(1+delta)-2*noise > D("3.13")
    assert PI/(1-delta)+2*noise < D("3.15")
    wait = D("30.8")*PI/(k.sqrt()*(1-delta))
    assert p.T+D(".02")+eta+wait+2/k < 4
    drift = (D(".12")+eta+wait/2)/4
    assert drift+D("7.56")*(1+delta)/(D("26.6")*D("3.14")) < D(".127")
    assert (1+D(".377")/k)*noise+(D(".12")+eta)*(D(".127")+(D(".12")+eta)/8) < D(".0191")
    e = D(".377")/k
    offset = D(".12")*D(".508")*(1+e)
    lower = 630*(D("3.13")*(1-e)**2-offset)/(PI*D("30.8")**2)
    upper = 630*(D("3.15")*(1+e)**2+offset)/(PI*D("26.6")**2)
    assert D(".64") < lower < upper < D(".92")
    assert D(".9")+D("2.125")*R**2/D(10**7).sqrt() < 1
    assert 190*60000 > R*k and 192*61500 < R*k*D(81)/64
    assert D(".64") < 630*190/(R*61500) < 630*192/(R*60000) < D(".92")


def coordinate(b):
    return 2*(F/b).ln()


def argument(b, far):
    x = coordinate(b)
    gap = 2*(b/far).ln()
    assert positive(gap)
    return 630*PI*x/gap**2


def label(b, far):
    if b == F:
        return 0
    return cut(argument(b, far))


def read(b, far, exact):
    bit = label(b, far) % 2
    if not exact:
        return p.read(b, far, bit)
    # Exact center pairs have R*s integral, including when the selected
    # first peak lies two returns beyond the marker.
    gap, x = 2*(b/far).ln(), coordinate(b)
    options = []
    j = bit
    while True:
        speed = PI*p.wait(j)/gap
        if positive(p.edge(j)-2-speed.sqrt()):
            break
        if positive(p.edge(j+1)+2-speed.sqrt()):
            options.append((j, speed))
        j += 2
    (j, speed), = options
    count = cut(R*speed+D(".5"))
    assert abs(R*speed-count) < p.GUARD and count >= 10**7
    phase = speed*x/PI+D(count)/2
    assert positive(PI/4+D(".236")-PI*abs(phase-cut(phase+D(".5"))))
    rank = cut(D(count)/2+count*x/(PI*R)+D(".5"))
    return j, count, rank


def trial(n, h, case, bias, pure=False):
    def take(offset, error):
        return p.sample(case, n, h+offset, error)
    near = [take(i, (-1)**i*bias) for i in range(3)]
    assert positive(D(".019998")-coordinate(near[0]))
    assert all(positive(coordinate(b)+D(".12")) and positive(D(".02")-coordinate(b))
               for b in near)
    j = p.choose(*near[:2])
    m = p.wait(j)
    pairs = [(b, take(i+m, -(-1)**i*bias)) for i, b in enumerate(near)]
    a = [argument(*pair) for pair in pairs]
    assert all(positive(v-u-D(".64")) and positive(D(".92")-v+u)
               for u, v in zip(a, a[1:]))
    codes = [label(*pair) for pair in pairs]
    if pure:
        assert codes == [(630*i*n*2)//(5*m*m) for i in range(3)]
    i = next(i for i, code in enumerate(codes) if (code-j) % 2 == 0)
    answer = read(*pairs[i], pure)
    return h, j, m, *codes, i, *p.show(*pairs[i]), *answer


def examples():
    for n in (10**7, 10**7+1, 12656250, 102334155, 1134903170):
        for case in range(5):
            for a in (-119, -60, 0, 19):
                h = cut(D(n)/2+n*a/(R*PI*1000)+D(".5")) if a else n//2
                for sign in (-1, 1):
                    bias = sign*D(".9")/(n*D(n).sqrt())
                    yield n, case, a, sign, *trial(n, h, case, bias)


def controls():
    for j in (0, 1, 2, 3, 10, 11, 20, 21, 40, 41):
        n = 2*((96*9**j)//8**j)*p.wait(j)
        row = trial(n, n//2, 0, D(0), True)
        assert row[1] == j
        yield n, *row


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    margins()
    tests, extra = list(examples()), list(controls())
    p.write("tests.csv", "n case a sign h j m L0 L1 L2 i b far decoded_j count index", tests)
    p.write("controls.csv", "n h j m L0 L1 L2 i b far decoded_j count index", extra)
    misses = [r[:4] for r in tests if r[-3:] != (r[5], r[0], r[4]+r[10])]
    misses += [r[:3] for r in extra if r[-3:] != (r[2], r[0], r[1]+r[7])
               or r[4:8] != (0, 0, 1, 2*(r[2] % 2))]
    if {r[10] for r in tests} != {0, 1, 2}:
        misses.append("start choices")
    if not min(r[7] for r in tests) < 0 < max(r[9] for r in tests):
        misses.append("floor signs")
    print("537 start totals", [sum(r[10] == i for r in tests) for i in range(3)])
    print("537 missed forecasts", misses)
