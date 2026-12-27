"""543. Commit to one of two starts from a shared pilot."""

import sys
from decimal import Decimal as D
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load():
    source = HERE.parent/"539-adjacent"/"adjacent.py"
    if not source.is_file():
        source = HERE/"source539.py"
    spec = spec_from_file_location("adjacent539", source)
    assert spec is not None and spec.loader is not None
    solver = module_from_spec(spec)
    old = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(solver)
    finally:
        sys.dont_write_bytecode = old
    return solver


c = load()
c.HERE = HERE
F, PI, R = c.F, c.PI, c.R
cut, pos, wait = c.cut, c.positive, c.wait


def constants():
    k = D(4*10**6)
    e = D(".25")/k
    assert D(161) < wait(0)/D("4101.5")
    assert wait(1)/D("4098.5") < 486
    assert PI*486/(D("4098.5")*(1-e)) < D(".373")
    assert PI*332/(2000*(1-e)) < D(".523")
    for digits, upper, start in (("4.42", "4.32", "4098.5"),
                                 ("4.05", "4.135", "2000")):
        a = D(digits)
        h = (D(upper)/2).exp()/R**D("1.5")+2/D(start)
        assert 2*h/(1-h/(k*2000)) < a
    # Endpoints suffice for a convex error bound.
    for v in (159, 486):
        error = 2*D("4.42")*(1+e)/(D("3.14")*v)
        span = PI*v/(D("4098.5")*(1-e))
        drift = (max(D(".12"), D(".02")+span/2)+D(".000000001"))/4
        assert error+drift < D(".058")
    for v, noise, span in [(161, "4.05", ".186"), (198, "4.84", ".523")]:
        for i in (0, 1):
            drift = (D(span)/100+2*PI*i/(k-D(".25")))/8
            rate = 2*(i+1)*D(noise)/(PI*v*D(".99"))
            assert (drift+rate)*D("1.000001") < (i+1)*D(".0167")
    diff = 3*D(".0167")
    assert D(".31")+diff < D(".361")
    assert D(".925")+(c.LAMBDA+D(".12"))*diff < D(".996")
    assert PI/2-D(".0235")+c.LAMBDA*(D(".4")-2*diff) > D("1.921")


def edge(h):
    return 2000 if h == 0 else 4110*3**(h-1)-10


def choose(b0, b1):
    estimate = (PI/(2*(b0/b1).ln())).sqrt()
    j = 0
    while pos(estimate-edge(j+1)):
        j += 1
    m = wait(j)
    return j, m, m*99//100


def candidates(x, speed, label, wide=False):
    if wide:
        width, cap = D(".361"), D(".996")
    elif label:
        width, cap = D(".31"), D(".925")
    else:
        width, cap = D(".35"), D(".99")
    start = max(10**7, -cut(R*(width-speed)))
    stop = cut(R*(speed+width))
    for n in range(start, stop+1):
        phase = speed*x/PI+D(n)/2
        index = cut(phase+D(".5"))
        if pos(cap-PI*abs(phase-index)-c.LAMBDA*abs(speed-n/R)):
            yield label, n, index


def commit(j, b0, pilot, length):
    x = 2*(F/b0).ln()
    q = PI*length/(2*(b0/pilot).ln())
    if j and pos(3*(edge(j)+2)**2+D(".04")-q):
        (_, _, index), = candidates(x, q, j)
        return 1, index % 2
    unsafe = any(index % 2 == 0 for _, _, index in candidates(x, 3*q, j+1, True))
    return 2, int(unsafe)


def read(b, far):
    x, gap = 2*(F/b).ln(), 2*(b/far).ln()
    answers = []
    h = 0
    while True:
        speed = PI*wait(h)/gap
        if pos(edge(h)-2-speed.sqrt()):
            break
        if pos(edge(h+1)+2-speed.sqrt()):
            answers.extend(candidates(x, speed, h))
        h += 1
    assert len(answers) in (1, 2)
    winner = answers[0] if answers[-1][2] % 2 else answers[-1]
    return len(answers), *winner


def select(first, pilot_at):
    j, m, length = choose(*first)
    branch, i = commit(j, first[0], pilot_at(length), length)
    return j, m, length, branch, i, first[i]


def tests():
    for n in (10**7, 10**7+1, 5*edge(1)**2//2, 5*edge(2)**2//2, 102334155):
        e = D(".9")/(n*D(n).sqrt())
        for case in range(5):
            for a in (-119, -60, 0, 19):
                H = cut(D(n+1)/2+n*a/(1000*PI*R)) if a else n//2

                def at(l, sign):
                    return c.sample(case, n, H+l, sign*e)

                for sign in (-1, 1):
                    for pilot in (-1, 1):
                        result = select([at(0, sign), at(1, -sign)],
                                        lambda l: at(l, pilot))
                        j, m, length, branch, i, b = result
                        for end in (-1, 1):
                            far = at(m+i, end)
                            yield (n, case, a, sign, pilot, end, H, j, m, length,
                                   branch, i, *c.show(b, far), *read(b, far))


def controls():
    for g in (0, 1, 2, 5, 10):
        for a in (0, 1):
            for h in (g, g+1):
                n = 50*3**g*wait(h)
                H = n//2+a*3**(h-g)

                def at(l):
                    return c.sample(0, n, H+l, 0)

                j, m, length, branch, i, b = select([at(0), at(1)], at)
                far = at(m+i)
                yield (g, a, n, H, j, m, length, branch, i,
                       *c.show(b, far), *read(b, far))


if __name__ == "__main__":
    constants()
    columns = "H j m L branch i b far labels decoded count index"
    rows = list(tests())
    c.write("tests.csv", "n case a sign pilot end "+columns, rows)
    print("wrong", sum(r[-3:] != (r[7], r[0], r[6]+r[11]) for r in rows))
    print("branch / start", [[sum(r[10:12] == (b, i) for r in rows)
                              for i in (0, 1)] for b in (1, 2)])
    print("ambiguous", sum(r[-4] == 2 for r in rows))
    extra = list(controls())
    c.write("controls.csv", "g a n "+columns, extra)
    print("controls", sum(r[-3:] == (r[4], r[2], r[3]+r[8]) for r in extra))
