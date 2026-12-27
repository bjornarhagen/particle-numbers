"""562. Use one halfway reading to settle the choice of start."""

import sys
from decimal import Decimal as D
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def load():
    source = ROOT.parent/"539-adjacent"/"adjacent.py"
    if not source.is_file():
        source = ROOT/"source539.py"
    spec = spec_from_file_location("source539", source)
    assert spec is not None and spec.loader is not None
    lib = module_from_spec(spec)
    old = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(lib)
    finally:
        sys.dont_write_bytecode = old
    lib.HERE = ROOT
    return lib


c = load()
F, PI, R, lam = c.F, c.PI, c.R, c.LAMBDA
pos, cut, wait = c.positive, c.cut, c.wait


def edge(h):
    return 2000 if not h else 4110*3**(h-1)-10


def width(DT):
    return D(".8554")+D(".048")*DT**2+D(".335")*max(0, D(".12")-DT/2)


def bound(u):
    v = max(D(161), 459*u.sqrt())
    return (D("14.601")+D("4.4")*u)/(D("3.14")*v)+u/16+D(".000002")


def constants():
    for u in map(D, ("0", ".123", ".24", ".374")):
        assert bound(u) < D(".042")
        transfer = bound(u) if u < D(".24") else D(".042")
        axis = lam+max(D(".12"), u/2)
        cost = width(u)+3*transfer*axis-D(".45")*max(0, u/2-D(".12"))
        assert cost+D(".00001") < PI/4+lam/5-D(".006")
    for u in (D(0), D(".524")):
        a = D(".001")+((c.T+D(".020002")+u)/2).exp()/R**D("1.5")
        assert 2*a/(1-a/D(8000000000)) < D("3.65")+D("2.2")*u


def possible(x, r, tolerance, angle, directed=0):
    for N in range(max(10**7, -cut(R*(tolerance-r))), cut(R*(r+tolerance))+1):
        e = r-N/R
        z = x*r+PI*N/2-directed*e
        I = cut(z/PI+D(".5"))
        v = abs(z-PI*I)
        if pos(angle-v-(0 if directed else lam*abs(e))):
            yield N, I


def select(first, next_peak):
    b0, b1 = first
    scale = (PI/(2*(b0/b1).ln())).sqrt()
    j = 0
    while pos(scale-edge(j+1)):
        j += 1
    m = wait(j)
    length = m//2
    x, y = (2*(F/b).ln() for b in first)
    z = 2*(F/next_peak(length)).ln()
    q = PI*length/(z-x)
    if j and pos(3*(edge(j)+2)**2+1-q):
        (n, H), = possible(x, q, D(".31"), D(".96"))
        branch, i = 1, (H+n) % 2
    else:
        extrapolation = 2*z-x-y+PI/q
        s = 3*PI*m/extrapolation
        axis = lam+max(0, x+extrapolation/2)
        tol = PI/4+D(".2")*axis-D(".006")
        warning = possible(x, s, D(".387"), tol, axis)
        branch, i = 2, int(any((n+I) % 2 == 0 for n, I in warning))
    return j, m, length, branch, i, first[i]


def read(start, end):
    x, gap = 2*(F/start).ln(), 2*(start/end).ln()
    d = max(D(0), x+gap/2)
    answers = []
    h = 0
    while True:
        r = PI*wait(h)/gap
        if pos(edge(h)-2-r.sqrt()) or (h and pos(gap-D(".373"))):
            break
        if pos(edge(h+1)+2-r.sqrt()):
            w, cap = (D(".31"), D(".925")) if h else (D(".35"), D(".99"))
            for N, I in possible(x, r, w, cap):
                if h and pos(wait(h)/r.sqrt()-D("278.5")):
                    error = r-N/R
                    angle = r*x+PI*(D(N)/2-I)-(lam+d)*error
                    if pos(abs(error)-D(".26")) or pos(abs(angle)+d/4-width(gap)):
                        continue
                answers.append((h, N, I))
        h += 1
    assert len(answers) in (1, 2)
    h, N, I = answers[-1]
    answer = answers[-1] if (N+I) % 2 == 0 else answers[0]
    return len(answers), *answer


def tests():
    for n in (10**7, 10**7+1, 35000001, 42025000, 42025001,
              379456000, 379456001, 102334155):
        eps = D(".99")/(D(n).sqrt()*n)
        for case in range(5):
            for a in (-119, -60, 0, 19):
                H = cut(D(n+1)/2+n*a/(R*1000*PI)) if a else n//2

                def at(l, sign):
                    return c.sample(case, n, H+l, sign*eps)

                for s0 in (-1, 1):
                    for s1 in (-1, 1):
                        first = at(0, s0), at(1, s1)
                        for pilot in (-1, 1):
                            selected = select(first, lambda l: at(l, pilot))
                            j, m, length, branch, i, b = selected
                            for end in (-1, 1):
                                far = at(m+i, end)
                                yield (n, case, a, s0, s1, pilot, end, H, j, m, length,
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
    tail = "H j m L branch i b far labels decoded count index"
    rows = list(tests())
    c.write("tests.csv", "n case a s0 s1 pilot end "+tail, rows)
    print("wrong", sum(r[-3:] != (r[8], r[0], r[7]+r[12]) for r in rows))
    print("branch / start", [[sum(r[11:13] == (b, i) for r in rows)
                              for i in (0, 1)] for b in (1, 2)])
    print("ambiguous", sum(r[-4] == 2 for r in rows))
    extra = list(controls())
    c.write("controls.csv", "g a n "+tail, extra)
    print("controls", sum(r[-3:] == (r[4], r[2], r[3]+r[8]) for r in extra))
