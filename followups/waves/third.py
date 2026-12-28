"""Three answers at pi/3. Integer contour proof and a floating cross-check."""

from itertools import product
import numpy as np

# a+b*w where w = i sqrt(3). Each polynomial has a common positive scale.
ONE = (1, 0)
ZERO = (0, 0)
PHASE = [(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c-3*b*d, a*d+b*c


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(x, n):
    return x[0]*n, x[1]*n


def convolve(a, b):
    ans = {}
    for j, x in a.items():
        for k, y in b.items():
            ans[j+k] = add(ans.get(j+k, ZERO), mul(x, y))
    return ans


def advance(a, direction):
    return {j: mul(x, PHASE[(-direction*j*j) % 6]) for j, x in a.items()}


def launch(s, h, p):
    # Q = (z-1)(z+(37+5w)/38), B = 1+z/4.
    q = {0: (-37, -5), 1: (-1, 5), 2: (38, 0)}
    g = advance(convolve(q, {0: (4, 0), 1: ONE}), -1)
    base = {j-1: scale(x, 65536) for j, x in g.items()}
    base[-2] = (38*4*2, 0)
    left = {0: (4*p, 0), -7: (s, s), 7: (-s, s)}
    right = {0: (4*p, 0), -49: (-3*h, h), 49: (3*h, h)}
    a = convolve(convolve(base, left), right)
    assert min(a) == -58 and max(a) == 58 and len(a) == 45
    return a, 38*4*2*65536*(4*p)**2


def norm(z):
    return z[0]**2+3*z[1]**2


def observe(a):
    powers = [norm(a.get(k, ZERO)) for k in range(-58, 59)]
    lags = convolve(a, {-j: (x, -y) for j, (x, y) in a.items()})
    assert lags[0] == (sum(powers), 0)
    return powers, [lags.get(k, ZERO) for k in range(-116, 117)]


def vertex(a, sector, j, d):
    # z = exp(2 pi i sector/3) (d+j*w)/(d-j*w) = num/den.
    num = mul(PHASE[2*sector], (d*d-3*j*j, 2*d*j))
    den = 2*(d*d+3*j*j)
    assert norm(num) == den**2
    powers = [ONE]
    for _ in range(58):
        powers.append(mul(powers[-1], num))
    total = ZERO
    for k, x in a.items():
        u, v = powers[abs(k)]
        b = mul(x, (u, v if k >= 0 else -v))
        total = add(total, scale(b, den**(58-abs(k))))
    return total, den**58


def certify(a, unit, floor):
    # floor is in millionths. Bound all intervening points by angular speed.
    speed = sum(abs(k)*(abs(u)+2*abs(v)) for k, (u, v) in a.items())
    size = 0

    def arc(sector, j, d, left, right):
        nonlocal size
        p, factor = left
        q, _ = right
        bound = 4*speed*10**6+floor*unit*d
        if norm(p)*(d*10**6)**2 <= (factor*bound)**2:
            assert d < 2**26, "no certificate"
            mid = vertex(a, sector, 2*j+1, 2*d)
            return (arc(sector, 2*j, 2*d, left, mid)
                    + arc(sector, 2*j+1, 2*d, mid, right))
        size += 1
        det = p[0]*q[1]-p[1]*q[0]
        return int(p[1] <= 0 < q[1] and det > 0)-int(q[1] <= 0 < p[1] and det < 0)

    turns = sum(arc(i, 0, 1, vertex(a, i, 0, 1), vertex(a, i, 1, 1)) for i in range(3))
    return turns, size


def diagnostic(s, h, p, a, unit, t):
    # Rebuild directly in complex arithmetic. The root count here is a diagnostic.
    x = np.arange(256)*np.pi/128
    z = np.exp(1j*x)
    u = -(37+5j*np.sqrt(3))/38
    c = np.polynomial.polynomial.polyfromroots([1, u, -4])/4
    g = np.polynomial.polynomial.polyval(z, c*np.exp(1j*np.arange(4)**2*np.pi/3))
    f = (g/z+z**(-2)/65536)*(1+1j*s*np.cos(7*x+np.pi/6)/p)
    f *= 1+1j*h*np.sqrt(3)*np.sin(49*x+np.pi/6)/p
    k = np.arange(-58, 59)
    estimate = np.fft.fft(f)[k]/256*np.exp(-1j*k*k*t*np.pi/3)
    exact = np.array([r+1j*np.sqrt(3)*v for r, v in
                      (a.get(int(j), ZERO) for j in k)])/unit
    assert np.max(abs(estimate-exact)) < 1e-11
    roots = np.roots(estimate[::-1])
    assert len(roots) == 116 and min(abs(abs(roots)-1)) > 1e-7
    return int(sum(abs(roots) < 1))-58


def main():
    for p in (256, 64):
        ref = None
        answers = []
        print("epsilon = 1/"+str(p))
        for s, h in product((1, -1), repeat=2):
            a, unit = launch(s, h, p)
            if ref is None:
                ref = unit, observe(a)
            assert (unit, observe(a)) == ref
            rows = []
            for t in (0, 1):
                b, v = (advance(a, 1), 2*unit) if t else (a, unit)
                floor = 100000 if not t else (1000 if p == 256 else 100)
                count, size = certify(b, v, floor)
                assert count == diagnostic(s, h, p, b, v, t)
                if t == 0:
                    assert count == 0
                rows.append((count, size, floor))
            answers.append(rows[1][0])
            print("signs", s, h, "(winding, arcs, floor in millionths)", *rows)
        assert answers == ([-1, 0, 0, 1] if p == 256 else [-1, 0, 0, 0])
        print("All 117 powers and all 233 brightness lags agree within this class.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
