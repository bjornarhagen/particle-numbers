"""Free spring line versus an ideal string. Exact rational traveling profiles.

Run python3 -B sampled_string.py with assertions enabled. Only the normal modes and the
permanently attached mass use floating point.
"""
from fractions import Fraction as Q
from math import cos, exp, fsum, pi, sin

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

HALF = Q(1, 2)
ZERO = (Q(0), Q(0))
STREAM = (1, -2, 0, 4, 1, -1, 3, 0, -3, 1, 2, -1, 1, 0, -2, 2, 1)


def at(q, i):
    return q[i] if 0 <= i < len(q) else 0


class Line:
    """Literal equal and opposite kicks on unit masses followed by drift."""
    def __init__(self, L):
        self.x = [0]*L
        self.v = [0]*L

    def step(self, q):
        self.v[0] += q
        for j in range(len(self.x)-1):
            d = self.x[j+1]-self.x[j]
            self.v[j] += d
            self.v[j+1] -= d
        self.x = [x+v for x, v in zip(self.x, self.v)]


# A pair of one-sided endpoint values specifies a linear function on a
# half-length segment. Interfaces may have jumps. Integrate analytically.
def area(a):
    return (a[0]+a[1])/4


def dot(a, b):
    return (2*a[0]*b[0]+a[0]*b[1]+a[1]*b[0]+2*a[1]*b[1])/12


def plus(a, b):
    return (a[0]+b[0], a[1]+b[1])


def pulse(kind, q):
    q = Q(q)
    if kind == "box":
        return ((2*q, 2*q), ZERO)
    if kind == "full":
        return ((q, q), (q, q))
    assert kind == "signed"
    return ((5*q, -q), (3*q, -3*q))


class String:
    """Exact half-time transport of R=(u_t-u_x)/2, B=(u_t+u_x)/2."""
    def __init__(self, L):
        self.r = [ZERO]*(2*L)
        self.b = [ZERO]*(2*L)
        self.left = Q(0)

    def sensors(self, refinement=1):
        z = self.left
        out = []
        for j, (r, b) in enumerate(zip(self.r, self.b)):
            z += area(b)-area(r)
            if (j+1) % (2*refinement) == refinement:
                out.append(z/refinement)
        return out

    def momentum(self):
        return sum(map(area, self.r)) + sum(map(area, self.b))

    def energy(self):
        return sum(dot(a, a) for a in self.r+self.b)

    def change_velocity(self, k, dv):
        delta = (Q(dv)/2,)*2
        self.r[k] = plus(self.r[k], delta)
        self.b[k] = plus(self.b[k], delta)

    def exchange(self, k, V):
        # Elastic collision with mass 1/2. Return the outgoing paddle velocity.
        w = 2*(area(self.r[k])+area(self.b[k]))
        self.change_velocity(k, V-w)
        return w

    def half_step(self, f=ZERO):
        incoming = self.b[0]   # B at x=0 over this half tick
        self.left += area(f)+2*area(incoming)
        right_edge = self.r[-1]
        self.r = [plus(incoming, f)[::-1]]+self.r[:-1]
        self.b = self.b[1:]+[right_edge[::-1]]
        return dot(f, f)+2*dot(f, incoming)  # work by boundary force

    def step(self):
        self.half_step()
        self.half_step()


def echo_tests(L, stream):
    line = Line(L)
    local = String(L)
    box = String(L)
    signed = String(L)
    work_box = work_signed = 0
    horizon = len(stream)+6*L
    for n in range(horizon):
        target = line.x
        assert local.sensors() == box.sensors() == signed.sensors() == target
        assert box.energy() == work_box
        assert signed.energy() == work_signed
        assert local.momentum() == box.momentum() == signed.momentum() == sum(stream[:n])
        if n < 2*L:
            predicted = sum(x*x for x in stream[:n])
            assert local.energy() == predicted
            assert work_box == 2*predicted
            assert work_signed == 5*predicted
        if stream == (1,):
            for j in range(L):
                count = sum(abs(j+HALF-2*k*L) < n for k in range(-5, 6))
                assert target[j] == count
                if n == 2*L-j:
                    assert target[j] == 2
        q = at(stream, n)
        line.step(q)
        local.change_velocity(0, 2*q)
        local.step()
        for f in pulse("box", q):
            work_box += box.half_step(f)
        for f in pulse("signed", q):
            work_signed += signed.half_step(f)
    return horizon*L


def hidden_test(L):
    line = Line(L)
    local, broad = String(L), String(L)
    local.change_velocity(0, 2)
    a = Q(1, 2*L)
    for h in range(2*L):
        i = (h+1)//2
        broad.change_velocity(h, 2*(h == 0)-2*a*(-1)**i)
    assert broad.momentum() == local.momentum() == 1
    assert local.energy() == 1 and broad.energy() == 1-a
    for n in range(6*L+1):
        assert local.sensors() == broad.sensors() == line.x
        if n == L:
            assert all(x == 1 for x in line.x)
            wl = 2*area(plus(local.r[-1], local.b[-1]))
            wb = 2*area(plus(broad.r[-1], broad.b[-1]))
            assert wl == 2 and wb == 2*(1-a)
        local.step()
        broad.step()
        line.step(int(n == 0))


def matched_test(L):
    equal = String(L)
    for h in range(2*L):
        i = (h+1)//2
        equal.change_velocity(h, 2*(h == 0)-Q(2, L)*(-1)**i)
    assert equal.momentum() == equal.energy() == 1
    # Double spatial and temporal coordinates and displacement to retain speeds.
    # Each computational half cell now covers a physical quarter cell.
    line = Line(L)
    pair = [String(2*L), String(2*L)]
    for s, speeds in zip(pair, [(3, 1), (1, 3)]):
        s.change_velocity(0, speeds[0])
        s.change_velocity(1, speeds[1])
        assert s.momentum()/2 == 1 and s.energy()/2 == Q(5, 4)
    captured = []
    for n in range(6*L+1):
        assert equal.sensors() == line.x
        assert pair[0].sensors(2) == pair[1].sensors(2) == line.x
        if n == L:
            assert area(plus(equal.r[-1], equal.b[-1])) == 1-Q(1, L)
            for s in pair:
                assert sum(area(plus(s.r[k], s.b[k])) for k in (-2, -1))/2 == 1
                # Test a separate branch and undo the swap to preserve later samples.
                speed = s.exchange(-1, 0)
                captured.append(speed/4)
                assert s.momentum()/2+speed/4 == 1
                assert s.energy()/2+speed*speed/8 == Q(5, 4)
                assert s.exchange(-1, speed) == 0
        equal.step()
        for s in pair:
            s.step()
            s.step()
        line.step(int(n == 0))
    assert captured == [Q(3, 4), Q(1, 4)]


def capture_test(L, stream):
    s = String(L)
    for n in range(len(stream)+L+1):
        values = s.sensors()
        assert values == [sum(stream[:max(0, n-j)]) for j in range(L)]
        before_e = s.energy()
        before_p = s.momentum()
        q = at(stream, n)
        # Disjoint half cells even for L=1.
        sent = s.exchange(0, 2*q)
        got = s.exchange(-1, 0)
        assert sent == 0 and got == 2*at(stream, n-L)
        assert s.energy() + got*got/4 == before_e + q*q
        assert s.momentum() + got/2 == before_p + q
        s.step()
    assert s.energy() == s.momentum() == 0
    assert s.sensors() == [sum(stream)]*L


def feedback_test(L):
    # The controller law sees only the current source and first sampled position.
    line, s = Line(L), String(L)
    x = y = 2
    v = w = Q(0)
    work = 0
    impulses = []
    for n in range(8*L+5):
        assert (x, v, line.x) == (y, w, s.sensors())
        q = max(-2, min(2, x-line.x[0]))
        assert q == max(-2, min(2, y-s.sensors()[0]))
        impulses.append(q)
        v -= q
        x += v
        line.step(q)
        for f in pulse("signed", q):
            old = w
            y += Q(w)/2 - area(f)/2 + (f[0]+2*f[1])/24
            w -= area(f)
            work += s.half_step(f) + (w*w-old*old)/2
        assert s.momentum()+w == 0
        assert s.energy()+w*w/2 == work
    assert len(set(impulses)) > 1
    return impulses[:10]


def controls():
    full = String(3)
    for f in pulse("full", 1):
        full.half_step(f)
    assert full.sensors()[0] == HALF
    box = String(3)
    y = w = Q(0)
    for f in pulse("box", 1):
        y += w/2-area(f)/2+(f[0]+2*f[1])/24
        w -= area(f)
        box.half_step(f)
    assert (w, y) == (-1, Q(-3, 4))
    # At t=1, sample x=3/4 instead of x=1/2.
    assert box.sensors()[0] == 1
    assert box.sensors()[0]+(box.b[1][0]-box.r[1][0])/4 == HALF
    # Width 1/4 midpoints exactly integrate the constant profiles at t=L-1/4.
    for L in range(1, 13):
        def packet(z):
            return int(min(z % (2*L), (-z) % (2*L)) < HALF)
        t = L-Q(1, 4)
        speeds = [packet(x-t)+packet(x+t) for x in (L-Q(3,8), L-Q(1,8))]
        assert speeds == [1, 2]
        assert Q(sum(speeds), 2)**2/4 == Q(9, 16)
    print("full-slot or shifted x gives 1/2, box recoil -3/4, early capture energy 9/16")


def continuous_mass_chain(L):
    # Initial unit momentum on site 0 in an undriven continuous mass chain.
    return 1/L + fsum(2/L*cos(k*pi/(2*L))**2*sin(omega)/omega
                      for k in range(1, L) for omega in (2*sin(k*pi/(2*L)),))


def attached_mass():
    # A constant incident speed a=2 lasts for 1/2 after reaching the mass.
    # Solve M v' = 2a-v analytically and compare the independent energy flux.
    for mass in (0.125, 0.5, 2.0):
        a, t = 2, 0.5
        decay = exp(-t/mass)
        v = 2*a*(1-decay)
        y = 2*a*(t-mass*(1-decay))
        returned = a*a*(t-4*mass*(1-decay)+2*mass*(1-decay*decay))
        assert 0 < y < 2
        assert abs(y+mass*v-2) < 1e-12
        assert abs(returned+mass*v*v/2-a*a*t) < 1e-12
        print("attached mass", mass, "position", f"{y:.9f}", "corrected", f"{y+mass*v:.9f}")


def main():
    comparisons = 0
    for L in range(1, 13):
        for stream in ((1,), STREAM):
            comparisons += echo_tests(L, stream)
            capture_test(L, stream)
        hidden_test(L)
        matched_test(L)
        history = feedback_test(L)
        u = continuous_mass_chain(L)
        assert (u == 1 if L == 1 else 0 < u < 1)
        print("L", L, "finite mechanical u0(1)", f"{u:.9f}",
              "distributed energy", 1-Q(1, 2*L), "feedback first ten", *history)
    print("exact line vs three string realizations, site-time pairs", comparisons)
    print("localized and distributed preparations agree through 6L for L=1..12")
    print("same energy, support and histogram, quarter-cell capture 3/4 and 1/4")
    print("exchange stream and feedback energy, momentum and output checks passed")
    controls()
    attached_mass()


if __name__ == "__main__":
    main()
