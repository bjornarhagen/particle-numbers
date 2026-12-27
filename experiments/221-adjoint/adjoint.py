"""221. Integrate a dual wave on the backward cone and certify its three traces."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate
from math import ceil, comb, factorial, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = F(int(F("4.8707084491")*2**40), 2**40)
DELTA = (D-F(77, 16))/2
SIZES = [DELTA]+[F(1, 16)]*77+[DELTA]
GRID = list(accumulate(SIZES, initial=F(0)))
Q, PHASE, MOMENT = 2**80, 2**96, 2**88
SHIFT = 1 << 37    # 16 times each grid coordinate has this denominator.
DAMP = F(".29591675057")
ETA = F("3e-11")
PI = F("3.14159"), F("3.14160")
STRIDE = 33
POINTS = [(i, k-i, i+STRIDE*(k-i)) for k in range(17) for i in range(k+1)]
LONG = [(i, k-i, i+STRIDE*(k-i)) for k in range(33) for i in range(k+1)]
MIXED = [(i*j, n, [u+STRIDE*v for u in range(i) for v in range(j)])
         for i, j, n in POINTS if i*j]
ROUND = sum(k for k, _, _ in MIXED)
SHIFTED = [n for _, _, n in POINTS]


def read(name, folder):
    p = HERE/(name+".csv")
    if not p.exists():
        p = HERE.parent/folder/p.name
    with p.open(newline="") as f:
        yield from csv.DictReader(f)


def save(name, fields, values):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(values)


def prerequisites():
    assert GRID[-1] == D
    for t in map(F, ("4.8707084490", "4.8707084492")):
        assert abs(t/D-1) < ETA and abs(t-D) < F("1.5e-10")
    b = F("26e-15")
    assert 2*(5*b+(F("1e-10")+5*b/4+28*b)/16) < F("2e-11")*(1-F(149, 512))
    q = F(5, 4)
    assert q**33/factorial(33)+F(2, PHASE) < F(4, PHASE)
    e = 0
    for i in range(128):
        e = (1+F(4, PHASE))*e+F(6, PHASE)
    assert e < F(1, 2**84)
    # Positive exponential bounds via the geometric tail.
    def exp_bound(x):
        return sum(x**j/factorial(j) for j in range(16))+x**16/factorial(16)/(1-x/17)
    assert exp_bound(q) < 4 and exp_bound(F(2)) < 8 and exp_bound(F(1, 64)) < 2
    assert (F("1.5e-10")/4 + 2*q**33/factorial(33) +
            2*F(1, 64)**17/factorial(17) + F(17, Q)) < F("5e-11")

    def atan(q):
        return sum((-1)**j*q**(2*j+1)/(2*j+1) for j in range(12))
    a, b = F(1, 5), F(1, 239)
    p = 16*atan(a)-4*atan(b)
    assert PI[0] < p-4*b**25/25 and p+16*a**25/25 < PI[1]


def references():
    ref, largest = [], 0
    for record in read("steps", "156-persist"):
        if record["id"] != "2":
            continue
        assert int(record["step"]) == len(ref)+1
        flat = list(map(int, record["coefficients"].split()))
        assert len(flat) == 17*257
        mag = deriv = tail = 0
        rows = []
        for j in range(17):
            row = [(k, c) for k, c in enumerate(flat[257*j:257*(j+1)], -128) if c]
            rows.append(row)
            for k, c in row:
                mag += abs(c)
                deriv += (64*j+abs(k))*abs(c)
                tail += abs(c)*abs(k)**17
        err = (F(tail, Q*64**17*factorial(17))+F(mag*8, Q*2**84)+
               F(2*17**2, MOMENT)+F(306, Q))
        largest = max(largest, deriv)
        ref.append((rows, err))
        if len(ref) == 78:
            break
    assert len(ref) == 78
    bound = F(largest, 4*Q)+F("2e-10")
    allowance = F("2e-11")+bound*F("1.5e-10")
    return [(r, e+allowance) for r, e in ref]


@lru_cache(maxsize=None)
def angles(x):
    t = x/4
    re = im = F(0)
    for j in range(33):
        u = (-1)**(j//2)*t**j/factorial(j)
        if j % 2:
            im += u
        else:
            re += u
    a, b = re*PHASE//1, im*PHASE//1
    x, y = PHASE, 0
    values = [(x, y)]
    for _ in range(128):
        x, y = (a*x-b*y)//PHASE, (a*y+b*x)//PHASE
        values.append((x, y))
    return values+[(x, -y) for x, y in values[:0:-1]]


def moments(rows, x):
    basis = angles(x)
    result = []
    for row in rows:
        a = [0]*17
        b = [0]*17
        for k, c in row:
            u, v = basis[k]
            u *= c
            v *= c
            for j in range(17):
                a[j] += u
                b[j] += v
                u, v = -k*v, k*u
        row = []
        for j, (u, v) in enumerate(zip(a, b, strict=True)):
            divisor = (Q*PHASE//MOMENT)*factorial(j)*64**j
            row.append((u//divisor, v//divisor))
        result.append(row)
    return result


@lru_cache(maxsize=None)
def transforms(sigma, h, l):
    # First translate the time variable. Then split two homogeneous forms
    # (-x-y)^n (-x+y)^m into the local monomials x^i y^(n+m-i).
    assert all((v*SHIFT).denominator == 1 for v in (sigma, 16*h, 16*l))
    c, a, b = (int(v*SHIFT) for v in (sigma, 16*h, 16*l))
    time = [[(k, comb(k, n)*c**(k-n)*SHIFT**(16+n-k)) for k in range(n, 17)]
            for n in range(17)]
    space = []
    for i, j, z in LONG:
        degree = i+j
        terms = []
        for n in range(max(0, degree-16), min(degree, 16)+1):
            m = degree-n
            v = sum((-1)**(n+i-k)*comb(n, k)*comb(m, i-k)
                    for k in range(max(0, i-m), min(i, n)+1))
            if v:
                terms.append((n, m, v))
        space.append((z, degree, a**i*b**j, terms))
    return time, space


def local(w, x, sigma, h, l):
    rows, err = w
    table = moments(rows, x)
    time, space = transforms(sigma, h, l)
    shifted = [[[0, 0] for _ in range(17)] for _ in range(17)]
    for n, choice in enumerate(time):
        for k, factor in choice:
            for j, (a, b) in enumerate(table[k]):
                t = shifted[n][j]
                t[0] += factor*a
                t[1] += factor*b
    A, B = [0]*1089, [0]*1089
    tail = 0
    for p, degree, multiplier, weights in space:
        a = b = 0
        for n, m, k in weights:
            u, v = shifted[n][m]
            a += u*k
            b += v*k
        if degree > 16:
            tail += multiplier*(abs(a)+abs(b))*SHIFT**(32-degree)
        else:
            divisor = (MOMENT//Q)*SHIFT**(16+degree)
            A[p] = multiplier*a//divisor
            B[p] = multiplier*b//divisor
    err += F(tail, MOMENT*SHIFT**48)
    e = F(ceil(Q*err), Q)
    assert e < F(".01")
    return A, B, e


def matrix(a, b):
    r, t, s = [0]*1089, [0]*1089, [0]*1089
    for i in SHIFTED:
        u, v = a[i], b[i]
        for j in SHIFTED:
            r[i+j] += u*a[j]
            t[i+j] += u*b[j]
            s[i+j] += v*b[j]
    op = [(0, 0, 0)]*1089
    norm = [0]*33
    for i, j, n in LONG:
        c = (17*Q*Q//16 if n == 0 else 0)-r[n]-s[n]
        op[n] = c-2*r[n], -2*t[n], c-2*s[n]
        x, y, z = op[n]
        norm[i+j] += abs(x)+2*abs(y)+abs(z)
    return op, norm


def rounded(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def boundary(j, x, y, op, e, start):
    l = SIZES[j]
    a = -(D-GRID[j])/4
    seed = sum(a**k/factorial(k) for k in range(33))
    series = [(seed*Q*(l/4)**m/factorial(m))//1 for m in range(17)]
    terms = []
    p = F(0)
    for n in range(33):
        k = n*STRIDE
        aa, ab, _ = op[k]
        p += l*F(ab, (n+1)*Q**2)
        u = v = 0
        for t in range(max(0, n-16), min(16, n)+1):
            u -= 2*series[t]*y[k-STRIDE*t]
            v -= 2*series[t]*x[k-STRIDE*t]
        terms.append(((aa*DAMP/2, ab*DAMP/2), (F(u), F(v))))
    edges = [[start[0]]+[(0, 0)]*16]
    errors = [F(0)]
    for f, allowance in enumerate(((42*e+149*F("5e-11"))/2, 2*(e+7*F("8e-11")))):
        values = [start[f+1]]
        tail = F(0)
        for n, row in enumerate(terms):
            if n < 16:
                values.append(tuple(rounded(v*l/((n+1)*Q)) for v in row[f]))
            else:
                tail += sum(map(abs, row[f]))
        edges.append(values)
        errors.append(F(136, Q)+l*(allowance+tail/Q**2))
    return edges, errors, (p, l*(42*e+149*ETA))


def reflect(lines):
    return [[(-x, y) for x, y in line] for line in lines]


def finish(line):
    return tuple(map(sum, zip(*line)))


def cell(top, side, op, sums, e, area, last):
    assert top[0] == side[0]
    a = [0]*1089
    b = [0]*1089
    for k in range(17):
        a[k], b[k] = top[k]
        a[k*STRIDE], b[k*STRIDE] = side[k]
    length, scale = area.numerator, area.denominator*Q**2
    for pairs, loc, shifts in MIXED:
        target = loc-STRIDE-1
        u = v = 0
        for pos in shifts:
            r, s, t = op[pos]
            x = a[target-pos]
            y = b[target-pos]
            u += r*x+s*y
            v += s*x+t*y
        div = pairs*scale
        a[loc] = (2*length*u+div)//(2*div)
        b[loc] = (2*length*v+div)//(2*div)
    norm = [0]*17
    right = [[0, 0] for _ in range(17)]
    bottom = [[0, 0] for _ in range(17)]
    trace = [0]*17
    for i, j, n in POINTS:
        x, y = a[n], b[n]
        norm[i+j] += abs(x)+abs(y)
        right[j][0] += x
        right[j][1] += y
        bottom[i][0] += x
        bottom[i][1] += y
        if last:
            for m in range(i+1):
                trace[m+j] += (-1)**m*comb(i, m)*y
    tail = sum(c*sum(sums[max(0, 15-k):]) for k, c in enumerate(norm))
    residual = F(ROUND, Q)+area*(F(tail, Q**3)+(42*e+149*F("7e-11"))*F(sum(norm), Q))
    return list(map(tuple, bottom)), list(map(tuple, right)), trace, residual


def cone():
    g = {int(r["step"]): 20*F(r["growth"]) for r in read("cone", "217-variational")
         if F(r["mass"]) == F(3, 2)}
    ref = references()
    traces = []
    panels = []
    tops, sides = {}, {}
    start = [(0, rounded(DAMP*Q)), (0, 0), (0, 0)]
    expense = [g[78]*(F("2e-11")+F(1, Q)), F(0), F(0)]
    mean = span = F(0)
    for k in range(79):
        for i in range(k+1):
            j = k-i
            h, l = SIZES[i], SIZES[j]
            time = D-GRID[i]-GRID[j]
            space = GRID[j]-GRID[i]
            n = min(77, 78-k)
            sigma = 16*time-n
            assert sigma <= 1 and sigma-16*(h+l) >= -1
            tick = ceil(16*time*(1+ETA))
            x, y, e = local(ref[n], space, sigma, h, l)
            op, sizes = matrix(x, y)
            allowance = (0, 0)
            p = (0, 0)
            if i == 0:
                right, budget, p = boundary(j, x, y, op, e, start)
                sides[0, j] = right
                tops[j, 0] = reflect(right)
                start = list(map(finish, right))
                allowance = budget[1:]
                mean += p[0]
                span += p[1]
                for r in range(3):
                    expense[r] += 2*g[tick]*budget[r]
            next_x, next_y = [], []
            limits = []
            pieces = []
            top = tops.pop((i, j))
            side = sides.pop((i, j))
            for r in range(3):
                a, b, c, limit = cell(top[r], side[r], op, sizes, e, h*l, k == 78)
                next_x.append(a)
                next_y.append(b)
                pieces.append(c)
                limits.append(limit)
                expense[r] += g[tick]*limit
            if k == 78:
                assert h == l
                traces.append((i, j, space-h, 2*h, *pieces))
            else:
                tops[i, j+1] = next_x
                sides[i+1, j] = next_y
            panels.append((i, j, tick, e, *limits, *allowance, *p))
        if k % 8 == 6:
            print("221 cell diagonal", k, flush=True)
    assert not tops and not sides
    return traces, panels, expense, (mean-span, mean+span)


def interval(name, source, **filters):
    row, = [r for r in read(name, source) if
            all(r[field] == str(value) for field, value in filters.items())]
    return F(row["lower"]), F(row["upper"])


def quotient(x, y):
    vals = [a/b for a in x for b in y]
    assert y[0] > 0
    return min(vals), max(vals)


def expand(x, margin):
    return x[0]-margin, x[1]+margin


def sqrt_scaled(x):
    assert x > 0
    lo = 2*PI[0]*(1-ETA)*x
    hi = 2*PI[1]*(1+ETA)*x
    base = 2**64
    return F(isqrt(int(lo*base**2)), base), F(isqrt(ceil(hi*base**2)-1)+1, base)


def moments_on_trace(traces):
    gram = [[F(0)]*3 for _ in range(3)]
    cosine, constant = [F(0)]*3, [F(0)]*3
    for _, _, left, size, *vec in traces:
        # Integrate both controls in units of 1/Q on every cut cell.
        poly = [F(0)]*49
        for n in range(0, 49, 2):
            scale = F((-1)**(n//2), factorial(n))
            for t in range(n+1):
                poly[t] += scale*comb(n, t)*left**(n-t)*size**t
        terms = [sum(c/(i+t+1) for t, c in enumerate(poly)) for i in range(17)]
        for i, row in enumerate(vec):
            cosine[i] += size/(2*Q)*sum(x*y for x, y in zip(row, terms))
            constant[i] += size/(2*Q)*sum(F(x, j+1) for j, x in enumerate(row))
            for j in range(i+1):
                gram[i][j] += size/Q**2*sum(F(x*y, t+l+1) for t, x in enumerate(row)
                                             for l, y in enumerate(vec[j]))
                gram[j][i] = gram[i][j]
    return gram, constant, cosine


def scale(traces, expense, p):
    g, constant, cosine = moments_on_trace(traces)
    data, controls = [], []

    def note(name, x):
        pair = x if isinstance(x, tuple) else (x, x)
        assert pair[0] <= pair[1]
        data.append((name, *pair))
        return x

    def compare(label, x, y, want=True):
        controls.append((label, x, y, int(want), int(x > y),
                         int(x > y if want else x < y)))

    def inner(a, b):
        return sum(a[i]*b[j]*g[i][j] for i in range(3) for j in range(3))

    k = note("k", interval("nodes", "183-slips", test="curvature"))
    s = note("s", interval("nodes", "183-slips", test="slope"))
    d = note("d", interval("constants", "196-cap", item="d"))
    note("P", p)
    assert all(abs(v-DAMP) < F("2e-11") for v in d)
    assert k[1] < 0 and p[1] < 0 and s[0] > 0
    values = [r for r in read("quadrature", "199-imaginary") if
              r["freq"] == "0" and r["slabs"] == "16"]
    assert len(values) == 78
    c = -4*sum(F(r["spatial"]) for r in values)
    e = 4*sum(F(r["spatial_error"]) for r in values)
    z = note("Z", (c-e, c+e))
    kr, nr = quotient(k, s), quotient(z, s)
    kappa = note("kappa", sum(kr)/2)
    nu = note("nu", sum(nr)/2)
    B, I, H = (-kappa, 1, 0), (-nu, 0, 1), (-nu-4*kappa, 4, 1)
    for key, value in zip("XYU", expense, strict=True):
        note("eps_"+key, value)
    ex, ey, eu = expense
    xx = note("nominal_X", sqrt_scaled(g[0][0]))[1]
    hr = (nr[0]+4*kr[0], nr[1]+4*kr[1])

    def increment(v):
        return max(map(abs, v))*ex+(v[1]-v[0])*xx/2
    eb = note("eps_B", ey+increment(kr))
    ei = note("eps_I", eu+increment(nr))
    eh = note("eps_H", ei+4*eb)
    shared = note("eps_H_shared", eu+4*ey+increment(hr))

    bb = inner(B, B)
    bnorm = note("norm_B", expand(sqrt_scaled(bb), eb))
    inorm = note("norm_I", expand(sqrt_scaled(inner(I, I)), ei))
    assert bnorm[0] > 0

    def restricted(a, delta, name):
        norm = sqrt_scaled(inner(a, a))[1]
        q = inner(a, a)-inner(a, B)**2/bb
        error = delta+eb*(norm+delta)/bnorm[0]
        return q, note("allowance_"+name, error)

    q, plain = restricted(I, ei, "I")
    q2, split = restricted(H, eh, "H")
    q3, combined = restricted(H, shared, "shared")
    assert q == q2 == q3
    compare("original_prediction", plain, split)
    compare("shared_vs_H", split, combined)
    compare("shared_vs_I", plain, combined)
    nominal = note("nominal_S0", sqrt_scaled(q))
    sol = note("S0", expand(nominal, min(plain, split, combined)))
    nlo = (2*p[0]*s[1]-4*k[1])/d[1]
    nhi = (2*p[1]*s[0]-4*k[0])/d[0]
    note("numerator", (nlo, nhi))
    assert nlo > 0
    if sol[0] > 0:
        cost = note("C0", quotient((nlo, nhi), sol))
        compare("cost_low", cost[0], F("1.04"))
        compare("cost_high", cost[1], F("1.14"), False)
    compare("S_low", sol[0], F("4.7"))
    compare("S_high", sol[1], F("5.1"), False)
    compare("unrestricted", inorm[0], 4*sol[1])

    for name, vec, error in [("B", B, eb), ("I", I, ei)]:
        mag = F(0)
        for _, _, left, size, *arrays in traces:
            mag += size/(2*Q)*sum(abs(sum(v*c for v, c in zip(vec, row)))
                                  for row in zip(*arrays))
        allowance = error+(ETA+F("1.5e-10")+F(5**49, factorial(49)))*mag
        for n, sample in [(0, constant), (4, cosine)]:
            y = sum(v*c for v, c in zip(vec, sample))
            key = name+"_"+str(n)
            note(key, (y-allowance, y+allowance))
            a, b = interval("slopes", "199-imaginary", moving=1, slabs=16, freq=n, test=name)
            compare("overlap_"+key, allowance+(b-a)/2, abs(y-(a+b)/2))
            compare("reverse_"+key, abs(y+(a+b)/2), allowance+(b-a)/2)
    return data, controls


def run():
    prerequisites()
    traces, panels, expense, p = cone()
    out, tests = scale(traces, expense, p)
    save("panels", "i j tick E X Y U right_Y right_U ray ray_error", panels)
    save("traces", "i j left width X Y U",
         ((i, j, x, h, *(" ".join(map(str, r)) for r in vectors))
          for i, j, x, h, *vectors in traces))
    save("bounds", "item lower upper", out)
    save("controls", "test x y predicted_gt observed_gt passed", tests)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
