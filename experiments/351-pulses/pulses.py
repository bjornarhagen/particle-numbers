"""Verify both 72-block launches with a separate trial and certificate process."""
import csv
import importlib.util
from contextlib import ExitStack
from decimal import localcontext
from fractions import Fraction as F
import math
import os
from pathlib import Path
import signal
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
S, SCALE = 2**116, 2**128
B = 2**272                        # Outward rounding for the map calculation
MASK = "000100100101001010010010010001000010001000010000100000000000000010000001"
NAMES = ("layers.csv", "endpoint.csv", "decisions.csv")
HEADERS = ("m n nodes E cubic U H B0 B1 B2 radius128 F128 Y128 mass4",
           "m j k P_re P_im A_re A_im B_re B_im left_re left_im right_re right_im",
           "m sqrtJ128 energy128 Y128 winding")


def mask():
    source = ROOT/"masks.csv"
    if not source.is_file():
        source = ROOT.parent/"160-binary"/"masks.csv"
    with source.open(newline="") as f:
        result, = [r["forward"] for r in csv.DictReader(f)
                   if r["case"] == "156" and r["N"] == "72"]
    assert result == MASK and len(result) == 72 and result.count("1") == 16
    return result


class Box:
    """Closed dyadic interval with integer endpoints in units of 1/B."""
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def constant(x):
        if isinstance(x, Box):
            return x
        assert isinstance(x, (int, F))
        return Box(math.floor(x*B), math.ceil(x*B))

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, x):
        x = Box.constant(x)
        return Box(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return x + (-self)

    def __mul__(self, x):
        x = Box.constant(x)
        bounds = [v*w for v in (self.lo, self.hi) for w in (x.lo, x.hi)]
        return Box(min(bounds)//B, -(-max(bounds)//B))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = Box.constant(x)
        assert x.lo*x.hi > 0
        if x.hi < 0:
            return (-self)/(-x)
        return self * Box(B*B//x.hi, -(-B*B//x.lo))

    def root(self):
        assert self.lo >= 0
        return Box(math.isqrt(B*self.lo), math.isqrt(B*self.hi)+1)

    def fixed(self):
        k = (self.lo*S+B//2)//B
        assert max(k*B-self.lo*S, self.hi*S-k*B)*2 < B
        return k

    def absv(self):
        return max(abs(self.lo), abs(self.hi))


def pi_enclosure():
    def atan(q):
        x = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(100))
        y = x + F(1, 201*q**201)
        return Box(math.floor(B*x), math.ceil(B*y))
    return 16*atan(5)-4*atan(239)


def matrices(p):
    v, k = Box.constant(F(1, 2)), 3
    while k < p:
        v, k = ((1+v)/2).root(), 2*k
    assert k == p
    cosine = [Box.constant(1), v]
    for _ in range(2, p):
        cosine.append(2*v*cosine[-1]-cosine[-2])
    cosine.append(Box.constant(-1))
    x = [(1-y)/2 for y in cosine]
    omega = [F(1, 2)]+[F(1)]*(p-1)+[F(1, 2)]
    C, D = [], []
    for i in range(p+1):
        c, d = [], []
        for j in range(p+1):
            t = (i*(p-j)) % (2*p)
            c.append(cosine[min(t, 2*p-t)]*(2*omega[i]*omega[j]/p))
            if i == j:
                d.append(Box.constant(0))
            else:
                fac = (-1)**(i+j)*omega[j]/(2*p*p*omega[i])
                d.append(Box.constant(fac)/(x[i]-x[j]))
        d[i] = -sum(d)
        # C has norm at most two by |cos|<=1 and the endpoint weights.
        assert sum(z.absv() for z in d) <= 2*B
        C.append(c)
        D.append(d)
    return x, C, D


def velocity(h, m, part, x, C):
    def node(t):
        if part == 0:
            return -3*h
        offset = ((part-1)*m) % 4
        arg = (offset + m*t)/4
        a = 2*arg if 2*offset+m <= 4 else 2*(1-arg)
        return h*(27*a*a*a*(10-15*a+6*a*a)-3)
    v = [node(t) for t in x]
    return [sum(a*b for a, b in zip(row, v)).fixed() for row in C]


def calibrate():
    pi = pi_enclosure()
    k = pi.lo*2**120//B
    assert pi.hi*2**120 < (k+1)*B
    h = pi/36
    result = [(h/8).fixed(), (h*h/4).fixed()]
    maps = {}
    for p in (24, 48):
        x, C, D = matrices(p)
        maps[p] = (x, C)
        result.append(p)
        result.extend(t.fixed() for t in x)
        for a in (C, D):
            result.extend(t.fixed() for row in a for t in row)
    for m in (1, 2):
        for part in range(5):
            result.extend(velocity(h, m, part, *maps[48 if part else 24]))
    return k, result


def setup(maps):
    magnitude = [0, 1]
    for x in (1 << 58, 1 << 64, S, 16*S):
        magnitude.extend(a for a in (x-1, x, x+1) if a <= 16*S)
    assert len(magnitude) == 13
    products = [(x*y)//S for a in magnitude for b in magnitude
                for x in (a, -a) for y in (b, -b)]
    return (" ".join(map(str, [*maps, mask(), *products, 351]))+"\n").encode()


def compile_programs(stack, reverse):
    cwd = Path.cwd()
    if (ROOT.parent.name == "experiments" and
            (cwd in (ROOT, ROOT.parent) or (not reverse and cwd == ROOT.parent.parent))):
        raise RuntimeError("Use a separate scratch build, e.g. python run.py 351")
    programs = []
    for name in ("trial", "certify"):
        binary = cwd / ("particle-numbers-351-pulses-"+name)
        fd = os.open(binary, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o700)
        stack.callback(binary.unlink, missing_ok=True)
        os.close(fd)
        args = [os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-pipe"]
        if name == "certify" and reverse:
            args.append("-DREVERSE")
        subprocess.run([*args, str(ROOT/(name+".cpp")), "-o", str(binary)], check=True)
        programs.append(str(binary))
    return programs


def certified_stream(maps, reverse=False):
    # The verifier reads its setup before getting a direct pipe from the
    # trial. The trial consumes its own entire setup before the first cell.
    source = ROOT/"diamonds.py"
    if not source.is_file():
        source = ROOT.parent/"349-diamonds"/"diamonds.py"
    spec = importlib.util.spec_from_file_location("diamonds349", source)
    diamonds = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    spec.loader.exec_module(diamonds)
    prefix = setup(maps)
    with localcontext() as ctx:
        ctx.prec = 103
        data = diamonds.prepare(diamonds.pi_value()/36).encode()

    def interrupted(signum, frame):
        raise SystemExit(128+signum)

    def terminate(proc):
        if proc.poll() is None:
            proc.kill()
        proc.wait()

    with ExitStack() as stack:
        for sig in (signal.SIGINT, signal.SIGTERM):
            stack.callback(signal.signal, sig, signal.signal(sig, interrupted))
        generator, verifier = compile_programs(stack, reverse)
        proof = subprocess.Popen([verifier], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        stack.callback(terminate, proof)
        proof.stdin.write(prefix)
        proof.stdin.flush()
        trial = subprocess.Popen([generator], stdin=subprocess.PIPE, stdout=proof.stdin)
        stack.callback(terminate, trial)
        proof.stdin.close()
        trial.stdin.write(data)
        trial.stdin.close()
        raw = proof.stdout.read()
        proof.stdout.close()
        assert proof.wait() == 0 and trial.wait() == 0, "351 stream failed"
    layers, endpoint = [], []
    for line in raw.splitlines():
        tag, *values = line.split()
        assert tag in (b"L", b"P")
        target = layers if tag == b"L" else endpoint
        target.append(list(map(int, values)))
    assert len(layers) == 1010
    return layers, endpoint


def ceiling(x):
    return math.ceil(x*SCALE)


def root_up(x):
    t = math.ceil(SCALE*SCALE*x)
    return 0 if not t else math.isqrt(t-1)+1


def steps(layers, h, h_upper):
    radii, defects = [], []
    m = layers[0][0]
    assert len(layers) == 505
    for n, row in enumerate(layers):
        assert len(row) == 10 and row[:2] == [m, n] and min(row[3:]) >= 0
        _, _, _, E, T, U, H, _, _, _ = row
        radii.append(root_up(F(U+2, S))+ceiling(F(22, 7)**2*F(H+2**27, 8*S)))
        defects.append(ceiling(4*F(E+2**45, S)/h**2 + F(T+2**39, S)))
    assert max(radii) <= 6*SCALE
    mass4 = [0]*505
    k = 6
    for n in range(503, -1, -1):
        R = F(max(radii[n:n+2]), SCALE)
        while F(17+k*k, 8) < 3*(R*R+F(1, 64)):
            k += 1
        mass4[n] = k
    b0, b1, b2 = layers[0][7:10]
    y = ceiling(F(b1+b2+2**41, S)/h + F(mass4[0]+1, 4)*F(b0+2**26, S))
    for n, row in enumerate(layers):
        row.extend([radii[n], defects[n], y, mass4[n]])
        if n == 504:
            break
        mu = F(mass4[n], 4)
        rate = (F(17, 16)+mu*mu)/(2*mu) - F(1, 4)
        x = rate*h_upper/16
        assert 0 <= x < 1
        y = math.ceil(((1+x)/(1-x))**4 * (y+h_upper*max(defects[n:n+2])/2))
    return y


def twice_square(a):
    """Twice the real square, keeping every Chebyshev mode."""
    b = [0]*(2*len(a)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(a):
            b[i+j] += x*y
            b[abs(i-j)] += x*y
    return b


def twice_abs(a):
    x, y = zip(*a)
    return [v+w for v, w in zip(twice_square(x), twice_square(y))]


def integral(a):
    return sum(F(a[i], 1-i*i) for i in range(0, len(a), 2))


def disk(P, left, right):
    x, y = P[0]
    r = sum(abs(a)+abs(b) for a, b in P[1:])+2**25
    assert r-2**25+abs(x)+abs(y) <= 6*S
    for i, j in (left, right):
        assert (i-x)**2+(j-y)**2 <= r*r
    return x*x+y*y > (r+5*S//4096)**2


def winding(vertices):
    total = 0
    for (x, y), (u, v) in zip(vertices, vertices[1:]+vertices[:1]):
        area = x*v-y*u
        assert area != 0 or x*u+y*v > 0, "chord contains zero"
        if y <= 0 < v and area > 0:
            total += 1
        if v <= 0 < y and area < 0:
            total -= 1
    return total


def endpoint(it, m, h):
    kinetic, potential = F(0), F(0)
    starts, ends = [], []
    disks = True
    for j in range(288):
        deg = sum(24*(1+int(MASK[(k % 288)//4])) for k in (j, j-504))
        P, A, Bv = [], [], []
        for k in range(deg+1):
            row = next(it)
            assert len(row) == 13 and row[:3] == [m, j, k]
            P.append(tuple(row[3:5]))
            A.append(tuple(row[5:7]))
            Bv.append(tuple(row[7:9]))
            if k == 0:
                starts.append(tuple(row[9:11]))
                ends.append(tuple(row[11:13]))
            else:
                assert not any(row[9:13])
        disks &= disk(P, starts[-1], ends[-1])
        kinetic += integral(twice_abs(A))+integral(twice_abs(Bv))
        v = [-x for x in twice_abs(P)]
        v[0] += 2*S*S
        potential += integral(twice_square(v))
    assert ends == starts[1:]+starts[:1]
    J = (kinetic/(S*h)**2 + potential/(16*S**4))/288
    return root_up(J), winding(starts), disks


def energy(j, y, h):
    norm = F(j+6*y, SCALE)+2*F(2**38, S)/h+9*F(2**25, S)
    return ceiling(4*F(22, 7)*norm**2)


def challenge(h, h_upper):
    square = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    assert winding(square) == 1 and winding(square[::-1]) == -1
    assert winding([(x+2, y) for x, y in square]) == 0
    assert not disk([(0, 0)], (0, 0), (0, 0))
    for test in (lambda: winding([(1, 0), (-1, 0), (0, 1)]),
                 lambda: disk([(S, 0)], (2*S, 0), (S, 0))):
        try:
            test()
        except AssertionError:
            pass
        else:
            raise AssertionError("bad chord accepted")
    rows = [[1, n, 1, S if n == 0 else 0, 0, S, 0, 0, 0, 0] for n in range(505)]
    steps(rows, h, h_upper)
    assert rows[1][12]*4096 >= SCALE
    assert energy(SCALE, 0, h)*1000 >= 939*SCALE


def generate():
    k, maps = calibrate()
    h = F(k, 36*2**120)
    upper = F(k+1, 36*2**120)
    challenge(h, upper)
    layers, traces = certified_stream(maps)
    it = iter(traces)
    decisions = []
    for m in (1, 2):
        segment = layers[(m-1)*505:m*505]
        assert segment[0][0] == m
        y = steps(segment, h, upper)
        j, w, disks = endpoint(it, m, h)
        e = energy(j, y, h)
        decisions.append([m, j, e, y, w])
        bootstrap = all(row[12]*4096 < SCALE for row in segment)
        protected = bootstrap and disks and 1000*e < 939*SCALE
        bets = {"turn": bootstrap and disks and w == 1-m,
                "barrier": bootstrap and 1000*e < 939*SCALE,
                "error": bootstrap and 40000*y < SCALE,
                "energy": bootstrap and 10*e < (1 if m == 1 else 8)*SCALE,
                "tight": bootstrap and 10**8*y < SCALE}
        print("351", m, "Y", y/SCALE, "energy", e/SCALE,
              "polygon", w, "protected", protected,
              "misses", [name for name, ok in bets.items() if not ok])
    assert next(it, None) is None
    return layers, traces, decisions


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for name, header, rows in zip(NAMES, HEADERS, generate()):
        with (ROOT/name).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(rows)
