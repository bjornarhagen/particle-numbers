"""Wave logic. Run python3 -B gates.py with NumPy. No files are modified."""
import json
from itertools import product
import math
import numpy as np

N, M, B = 256, 16384, 32
FIRST = 524288
D = 1/B**2
TAU = math.tau
Q = TAU*np.arange(M)/M
PAIRS = list(product((0, 1), repeat=2))
PHI = math.atan2(3, 4)


def unit(f):
    if np.min(abs(f)) <= 1e-12:
        raise ValueError("undefined direction")
    return f/abs(f)


def turn(k, n=N):
    return np.exp(1j*k*TAU*np.arange(n)/n)


def factor_a(bit, x):
    return 1+1j*(1-2*bit)*(3*np.cos(x)+8*np.cos(2*x+PHI))


def factor_b(bit, x, shift=0.):
    return 1+1j*(1-2*bit)*6*np.cos(3*(x+shift)+PHI)


def source(a, b, n=N, offset=0., wait=np.pi/2, misalign=0., phase=0.):
    # Sample the product above its bandwidth first, even for coarse controls.
    x = TAU*np.arange(32)/32
    launch = factor_a(a, x)*factor_b(b, x, misalign)
    k = np.arange(-5, 6)
    c = np.fft.fft(launch)[k]/32
    p = TAU*(np.arange(n)+offset)/n
    return np.exp(1j*(phase+p[:, None]*k))@(c*np.exp(-1j*wait*k*k))


def edges(x, y, sensor="cut"):
    n = len(x)
    assert len(y) == n
    data = unit(x)[:, None]*unit(y)[None, :]
    angle = (np.angle(data)/TAU) % 1.
    raw = np.stack([np.roll(angle, -1, axis=j)-angle for j in range(2)])
    if np.min(abs(abs(raw)-.5)) <= 1e-11:
        raise ValueError("antipodal")
    signed = -np.rint(raw)
    if sensor == "step":
        signed += raw
    elif sensor == "unsigned":
        signed = abs(signed)
    else:
        assert sensor == "cut"
    return n*signed


def propagate(g, start=FIRST):
    # Diagonalize the four-neighbor stencil, never extracting an integer.
    # The kept modes depend only on grid and clock. Compare literal runs in check.py.
    n = g.shape[-1]
    v = np.sin(np.pi*np.arange(n)/n)**2
    lam = 1-(v[:, None]+v[None, :])/2
    keep = lam**start >= 1e-24
    a = np.fft.fft2(g, axes=(-2, -1)).real[:, keep]/n**2
    time = start+np.arange(M)
    modes = lam[keep]
    at = np.zeros((2, M))
    for k in range(0, len(modes), 32):
        q = modes[k:k+32, None]
        at += a[:, k:k+32]@(q**time)
    return at, time


def device(x, y, ramp=0, start=FIRST, sensor="cut", bias=0., stale=0., gain=1.):
    g, time = propagate(edges(x, y, sensor), start)
    g[0] += bias
    r = (g*time/M)*gain
    r[0] += stale
    a, b = TAU*r
    z = D-(2-np.cos(a)-np.cos(b))+1j*(g[0]*np.sin(a)+g[1]*np.sin(b))/B
    return z*np.exp(1j*ramp*Q)


def special(a, b, partner=2, ramp=-1, receiver=None, **kwargs):
    f = source(a, b, **kwargs)
    return device(f, turn(partner, len(f)), ramp, **(receiver or {}))


def wiring(name, x, y, **controls):
    # Returns the actual complex M-ring. No assessment or decoder inside.
    n = len(x)
    minus = turn(-1, n)
    if name == "nand":
        return device(x*minus, y*minus, **controls)
    if name == "not":
        return device(x*minus, turn(0, n), **controls)
    if name == "and":
        return device(x*minus.conj(), y*minus.conj(), -1, **controls)
    if name == "or":
        return device(x, y, **controls)
    if name == "unshifted":
        return device(unit(x)*unit(y), turn(2, n), -1, **controls)
    if name == "xor":
        return device(unit(x)*unit(y)*turn(1, n), turn(2, n), -1, **controls)
    raise ValueError(name)


def link(z, n=N, offset=0):
    assert M % n == 0
    return z[(offset+np.arange(n)*(M//n)) % M]


def four(x, y):
    t = link(wiring("nand", x, y))
    left = link(wiring("nand", x, t))
    right = link(wiring("nand", y, t))
    return t, left, right, wiring("nand", left, right)


def shape(bit, j, n=N):
    t = TAU*np.arange(n)/n
    base = bit*t
    if j == 0:
        return np.exp(1j*base)
    if j == 1:
        return (1.2+.98*np.cos(7*t+.3))*np.exp(1j*(base+4.3*np.sin(18*t)+2.1))
    if j == 2:
        return np.exp(1j*(base+1.49*(-1.)**np.arange(n)+.811))
    if j == 3:
        # One .4-turn step, paid back gradually over the remaining edges.
        lift = np.r_[0., .4+(bit-.4)*np.arange(n-1)/(n-1)]
        return (1.1+.7*np.sin(t))*np.exp(1j*TAU*lift)
    raise ValueError(j)


# Only tests below this line read degrees.
def read(z):
    q = np.roll(z, -1)
    e = q-z
    t = np.clip(-(z.conj()*e).real/np.maximum(abs(e)**2, 1e-300), 0., 1.)
    if np.min(abs(z+t*e)) < 1e-12:
        raise ValueError("zero on polygon")
    steps = np.angle(z.conj()*q)/TAU
    total = sum(steps)
    assert abs(total-round(total)) < 1e-8
    return int(round(total))


def step(z):
    return float(max(abs(np.angle(np.roll(z, -1)*z.conj())))/TAU)


def audit(z, expected):
    assert read(z) == expected
    a = link(z) if len(z) == M else z
    assert read(a) == expected and step(a) <= .49
    return step(a)


def run_source():
    out = {}
    def trial(**kw):
        return [read(special(a, b, **kw)) for a, b in PAIRS]
    z = [special(a, b) for a, b in PAIRS]
    truth = [0, 1, 1, 0]
    assert [read(v) for v in z] == truth
    out["nominal"] = truth
    out["interface_steps"] = [audit(v, t) for v, t in zip(z, truth)]
    out["origin_real"] = [float(source(a, b, wait=0.)[0].real) for a,b in PAIRS]
    for p in (0., .61, np.pi, 4.037):
        at = [int(source(a, b, wait=0., phase=p)[0].real > 0) for a,b in PAIRS]
        out["phase %.3f" % p] = {"origin": at, "ring": trial(phase=p)}
    out["two_site"] = []
    for a, b in PAIRS:
        f = source(a, b, wait=0.)
        out["two_site"].append(float((f[0]*np.conj(f[N//2])).real))
    out["grid"] = {str(n): [trial(n=n, offset=d) for d in (0., .25, .5, .75)]
                   for n in (8, 16, 32, 40, 64, 128, 256)}
    out["delta_wait"] = {str(d): trial(wait=np.pi/2+d)
                         for d in (-.05, -.01, -.001, -.0001, .0001, .001, .01, .05)}
    out["wait_zero"] = trial(wait=0.)
    out["misalign"] = {str(d): trial(misalign=d) for d in (.001, .025, .1, .25, .5, np.pi)}
    out["partner"] = {str(k): trial(partner=k) for k in (0, 1, 2, 3, 4)}
    out["removed_output_ramp"] = trial(ramp=0)
    out["step_sensor"] = trial(receiver={"sensor":"step"})
    out["unsigned_sensor"] = trial(receiver={"sensor":"unsigned"})
    out["start"] = {str(k): trial(receiver={"start":k}) for k in
                    (8192, 32768, 131072, FIRST+31, FIRST+M//2)}
    out["fractional_gain_error"] = {str(d):trial(receiver={"gain":1+d})
                                    for d in (1e-7, 1e-4, .001, .01)}
    out["peak_step"] = max(step(source(a,b)) for a,b in PAIRS)
    assert out["step_sensor"] == truth and out["partner"]["0"] == truth
    return out

def circuits():
    out = {}
    ops = {"nand": [1, 1, 1, 0], "or": [0, 1, 1, 1], "not": [1, 1, 0, 0],
           "and": [0, 0, 0, 1], "unshifted": [1, 0, 0, 1], "xor": [0, 1, 1, 0]}
    for op, truth in ops.items():
        values = {str(j): [] for j in range(4)}
        worst = 0.
        for i, (a,b) in enumerate(PAIRS):
            for j in range(4):
                z = wiring(op, shape(a, j), shape(b, j))
                values[str(j)].append(read(z))
                if op not in ("xor", "unshifted") or j == 0:
                    worst = max(worst, audit(z, truth[i]))
        out[op] = {"shapes": values, "worst_checked_step": worst}

    tests = 0
    max_step = 0.
    for a, b in PAIRS:
        for i, j in product(range(4), repeat=2):
            x, y = shape(a, i), shape(b, j)
            t, left, right, z = four(x, y)
            # Independent test harness after the last contact has emitted the ring.
            mid = 1-a*b
            for wave, bit in [(x,a), (y,b), (t,mid), (left,1-a*mid),
                              (right,1-b*mid), (z,a^b)]:
                value = audit(wave, bit)
                if wave is not x and wave is not y:
                    max_step = max(max_step, value)
            tests += 1
    out["four_nand"] = dict(checked=tests, worst_generated_step=max_step)
    rows = []
    for a,b,c in product((0,1), repeat=3):
        x, y, third = shape(a,1), shape(b,2), shape(c,3)
        u = wiring("nand", x, y)
        v = special(a,b)
        first = wiring("nand", link(u), third)
        second = wiring("nand", link(v), third)
        audit(u,1-a*b)
        audit(v,a^b)
        audit(first,1-(1-a*b)*c)
        audit(second,1-(a^b)*c)
        rows.append([a,b,c,read(first),read(second)])
    out["chains"] = rows
    return out


def controls():
    out = {}
    for op in ("nand","and","source"):
        rings = [(special(a,b) if op=="source" else wiring(op,shape(a,0),shape(b,0)))
                 for a,b in PAIRS]
        out[op] = {}
        for n in (16,32,64,128,256):
            # Distinct alignment offsets in units of register sites.
            trials = sorted(set([0, M//(4*n), M//(2*n), 3*M//(4*n)]))
            if n == N:
                trials = range(M//N)
            misses = rejects = 0
            peak = 0.
            for z in rings:
                w = read(z)
                for j in trials:
                    wire = link(z,n,j)
                    try:
                        misses += int(read(wire) != w)
                        peak = max(peak, step(wire))
                        rejects += int(step(wire) > .49)
                    except ValueError:
                        rejects += 1
            out[op][str(n)] = dict(tests=4*len(trials), wrong=misses,
                                   outside=rejects, peak=peak)
    def trial(**kw):
        return [read(wiring("nand",shape(a,0),shape(b,0),**kw)) for a,b in PAIRS]
    out["nand_stale_x"] = {str(delta):trial(stale=delta) for delta in (.001,.01,.25,1.)}
    out["nand_bias_x"] = {str(delta):trial(bias=delta) for delta in (1e-7,.0001,.001)}
    try:
        bad = turn(0)
        bad[1] = -1
        device(bad,turn(0))
    except ValueError as exc:
        assert str(exc) == "antipodal"
        out["tie"] = "rejected"
    else:
        raise AssertionError("undetected tie")
    # Test the actual three phases, not a decoded label as a replacement.
    worse = 0.
    for a,b in PAIRS:
        z = wiring("nand", shape(a, 2), shape(b, 3))
        for offset in (0, 13, 32, 55):
            for scale in (1., .25, 4.):
                transferred = scale*link(z,N,offset)
                noise = scale*(D/8)*np.exp(1j*(np.arange(N)*3.08+.71))
                result = wiring("nand", transferred+noise, shape(1,3))
                audit(result,a*b)
                worse = max(worse,step(transferred+noise))
    out["noisy_transfer"] = dict(tests=48, max_step=worse)
    # A one-bit polygon can lose its turn when coarsened.
    one = wiring("nand", shape(0,0),shape(1,0))
    z = link(one, 32, M//64)
    w = wiring("nand", z, turn(1,32))
    out["coarse_chain"] = [read(one),read(z),read(w)]
    assert out["coarse_chain"] == [1,0,1]
    for op in ("nand","and","source"):
        assert out[op]["256"]["wrong"] == out[op]["256"]["outside"] == 0
    return out


def separate(wave, t=.875, shift=0., wait=np.pi/2):
    n = len(wave)
    x = TAU*np.arange(n)/n+shift
    g = wave*(1+t*np.sin(x)-1j*np.cos(x))
    k = np.rint(np.fft.fftfreq(n)*n)
    return np.fft.ifft(np.fft.fft(g)*np.exp(-1j*k*k*wait))


def front():
    t = TAU*np.arange(N)/N
    sources = [factor_a, factor_b]
    out = {}
    for key, kw in [("primary",{}), ("weaker",{"t":.5}), ("shift",{"shift":.5}),
                    ("wait_zero",{"wait":0.}), ("early",{"wait":np.pi/2-.01}),
                    ("late",{"wait":np.pi/2+.01})]:
        rows = {}
        for p,q in product(range(2), repeat=2):
            raw = []
            for a,b in PAIRS:
                x = separate(sources[p](a,t),**kw)
                y = separate(sources[q](b,t),**kw)
                z = wiring("nand",x,y)
                raw.append(read(z))
                if key == "primary":
                    audit(x,a)
                    audit(y,b)
                    audit(z,1-a*b)
            rows[str(p)+str(q)] = raw
        out[key] = rows
    # All external data are complex arrays on the two sign ports.
    truths = {}
    for op in ("and","or","not","nand","four"):
        answers = []
        for a,b in PAIRS:
            x = separate(factor_a(a,t))
            y = separate(factor_b(b,t))
            result = four(x,y)[-1] if op == "four" else wiring(op,x,y)
            answers.append(read(result))
        truths[op] = answers
    assert truths == {"nand":[1,1,1,0], "or":[0,1,1,1], "and":[0,0,0,1],
                      "not":[1,1,0,0], "four":[0,1,1,0]}
    out["A_B"] = truths
    out["shape_steps"] = [step(separate(src(a,t))) for src in sources for a in range(2)]
    out["chain"] = []
    for a,b,c in product((0,1),repeat=3):
        x = separate(factor_a(a,t))
        y = separate(factor_b(b,t))
        first = wiring("nand",x,y)
        last = wiring("nand",link(first),separate(factor_a(c,t)))
        audit(last,1-(1-a*b)*c)
        out["chain"].append(read(last))
    return out


def baselines():
    def sum_edges(u):
        raw = (np.angle(unit(u))/TAU) % 1.
        return float((-np.rint(np.roll(raw,-1)-raw)).sum())
    rows = []
    for a,b in PAIRS:
        f = source(a,b)
        x = shape(a,3)*turn(-1)
        y = shape(b,2)*turn(-1)
        rows.append([int(abs(sum_edges(f))>1.5),
                     int(sum_edges(x)+sum_edges(y)<-.5)])
    assert rows == [[0,1],[1,1],[1,1],[0,0]]
    return rows


def main():
    data = {"source":run_source(),"circuits":circuits(),"controls":controls(),
            "converter":front(),"baselines":baselines()}
    print(json.dumps(data, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
