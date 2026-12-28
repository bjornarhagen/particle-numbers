"""Independent polynomial certificates for results.csv. Requires NumPy for guesses only."""

import csv
from itertools import combinations, product
from math import comb
from pathlib import Path

import numpy as np


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def times(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def mag(a):
    return sum(map(abs, a))


def sq(a):
    return a[0]**2+a[1]**2


def scale(a, n):
    return (a[0]*n, a[1]*n)


def conj(a):
    return (a[0], -a[1])


def exact_data(c):
    # Unwrapped nonnegative lags, negative lags follow by conjugation.
    out = []
    for lag in range(len(c)):
        v = (0, 0)
        for j in range(len(c)-lag):
            v = add(v, times(c[j+lag], conj(c[j])))
        out.append(v)
    return tuple(map(sq, c)), tuple(out)


def rebuild(k, s, h):
    # Direct Laurent coefficient formulas, independently expanded.
    if k == 2:
        return [(n, 0) for n in (-s, -2*s, 2, 2*s, s)]
    if k == 3:
        return [(64, 0), (-32*h, 64*s), (64-40*h, -(80+32*h)*s), (-35, 100*s),
                (64+40*h, -(80-32*h)*s), (32*h, 64*s), (64, 0)]
    assert k == 5
    v = s*h
    return [(-168*v, 576*v), (-180*v, 135*v), (90*h, 120*h),
            (120*s-180*v, 160*s+135*v), (-600*v, 75*s), (50, 0),
            (-600*v, 75*s), (-120*s-180*v, 160*s-135*v),
            (-90*h, 120*h), (-180*v, -135*v), (-168*v, -576*v)]


# A ball has radius R/D. All operations after guessing the centers are integer.
D = 10**10
R = 128
ZERO = (0, 0)


def shifted(c, tick):
    # Upper or lower approximation to 1/sqrt(2) from the Pell recurrence.
    u, v = 1, 0
    for _ in range(48):
        u, v = u+2*v, u+v
    assert abs(u*u-2*v*v) == 1
    assert 2*(v-1)**2 < u*u < 2*(v+1)**2
    a, err = [], []
    k = len(c)//2
    for j, z in enumerate(c, -k):
        if tick == 0 or not (j % 2):
            # j divisible by 2 gives +1 at pi/2 and (-1)^(j/2) at pi/4.
            neg = tick == 1 and (j//2) % 2
            a.append(scale(z, -u if neg else u))
            err.append(0)
        elif tick == 1:
            a.append(times(z, (v, -v)))
            err.append(2*mag(z))
        else:
            assert tick == 2
            a.append(times(z, (0, -u)))
            err.append(0)
    return a, err


def disks(c, tick):
    coeff, error = shifted(c, tick)
    degree = len(c)-1
    guess = np.roots([complex(x, y) for x, y in reversed(coeff)])
    assert len(guess) == degree
    centers = [(round(float(z.real)*D), round(float(z.imag)*D)) for z in guess]
    for i, z in enumerate(centers):
        assert sq(z) < (D-R)**2 or sq(z) > (D+R)**2
        assert all(sq(add(z, scale(w, -1))) > (2*R)**2 for w in centers[:i])
        powers = [(1, 0)]
        for _ in range(degree):
            powers.append(times(powers[-1], z))
        # D^degree P((z+R y)/D) = sum b_m y^m, |y|=1.
        b = [ZERO]*(degree+1)
        budget = 0
        for j, a in enumerate(coeff):
            budget += error[j]*(mag(z)+R)**j * D**(degree-j)
            for m in range(j+1):
                t = scale(times(a, powers[j-m]), D**(degree-j)*comb(j, m)*R**m)
                b[m] = add(b[m], t)
        other = sum(mag(t) for m, t in enumerate(b) if m != 1)
        assert max(map(abs, b[1])) > other+budget
    return centers


def root_options(centers):
    # Invert the circle by z -> 1/conj(z), expanding disks conservatively.
    options = []
    for z in centers:
        assert sq(z) > (D//4+R)**2
        raw = tuple(x*D*D//sq(z) for x in z)
        if sq(z) < D**2:
            options.append((z, raw))
        else:
            options.append((raw, z))
    r = 16*R+2
    flat = [x for pair in options for x in pair]
    for i, x in enumerate(flat):
        assert all(sq(add(x, scale(y, -1))) > (2*r)**2 for y in flat[:i])
    for x, y in options:
        assert sq(x) < (D-r)**2 and sq(y) > (D+r)**2
    return options, 2*r


def possible(roots, uncertainty, c):
    # Fix the leading coefficient with the otherwise irrelevant global phase.
    # Keep Gaussian integer coefficient centers and L1 errors scaled by D^j
    # after j factors. Discard only by a strict failed power constraint.
    poly, errors = [c[-1]], [0]
    for z in roots:
        b, e = [ZERO]*(len(poly)+1), [0]*(len(poly)+1)
        for j, val in enumerate(poly):
            b[j] = add(b[j], scale(times(val, z), -1))
            b[j+1] = add(b[j+1], scale(val, D))
            e[j] += errors[j]*(mag(z)+uncertainty)+uncertainty*mag(val)
            e[j+1] += errors[j]*D
        poly, errors = b, e
    for a, b, e in zip(c, poly, errors, strict=True):
        if abs(sq(a)*D**(2*len(roots))-sq(b)) > e*(2*mag(b)+e):
            return False
    return True


def class_upper(c, centers):
    k = len(c)//2
    options, uncertainty = root_options(centers)
    count = 0
    for inside in combinations(range(2*k), k):
        roots = [pair[int(i not in inside)] for i, pair in enumerate(options)]
        count += possible(roots, uncertainty, c)
    print("K", k, "inside choices", comb(2*k, k), "not excluded by powers", count)
    return count

def stress():
    # A four-point camera misses the changed second sine.
    one = rebuild(2, 1, 0)
    wrong = [(1, 0), (-2, 0), (2, 0), (2, 0), (-1, 0)]
    powers, lags = exact_data(one)
    assert exact_data(wrong)[0] == powers and exact_data(wrong)[1] != lags
    for z in [(1, 0), (0, 1), (-1, 0), (0, -1)]:
        def image(c):
            v = ZERO
            for a in c[::-1]:
                v = add(times(v, z), a)
            return sq(v)
        assert image(one) == image(wrong)
    print("Four marked samples accept an invalid brightness match. Full lags reject it.")

    # Diagnostic only. The proof of the gate construction does not use sampling.
    for n in range(1, 4):
        d = (1 << n)-1
        M = 3*d
        band = d+M*(9**n-1)//8
        gates = [j for j in range(n) for _ in range(1 << j)]
        cuts = [np.pi*(i/d+1/(9*d*9**j)) for i, j in enumerate(gates)]
        seen = set()
        for pp in (6, 7):
            L = 1 << (band.bit_length()+pp)
            x = np.arange(L)*(2*np.pi/L)
            factor = np.ones_like(x)
            for u in cuts:
                factor *= 2*np.sin(x-u)
            # Rescaling the odd envelope leaves the signs at its roots unchanged.
            odd = factor/(1 << d)
            assert np.max(abs(odd)) <= 1+1e-12
            for signs in product((-1, 1), repeat=n):
                f = 2.+odd
                for j, s in enumerate(signs):
                    f = f*(1+2j*s*np.sin(M*9**j*x))
                # Advance the modes of the finely sampled field, not the cut formula.
                a = np.fft.fft(f)
                assert np.max(abs(a[band+1:L-band])) < L*1e-9
                a[1::2] *= -1j
                out = np.fft.ifft(a)
                step = np.angle(np.roll(out, -1)*np.conj(out))
                got = round(step.sum()/(2*np.pi))
                expected = -sum((1 << j)*s for j, s in enumerate(signs))
                assert got == expected, (n, pp, signs, got, expected)
                seen.add(got)
        assert seen == set(range(-d, d+1, 2))
        print("Sampled gate check", n, "signs, K", band, "answers", sorted(seen))


def check():
    path = Path(__file__).resolve().parent/"results.csv"
    with path.open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == "K s h scale tick turns floor100 vertices re_im_low_to_high".split()
        size = 0
        for k in (2, 3, 5):
            members = set()
            bounds = None
            outcomes = {}
            ref = None
            for s, h in product((1, -1), (0,) if k == 2 else (1, -1)):
                c = rebuild(k, s, h)
                info = exact_data(c)
                if ref is None:
                    ref = info
                assert info == ref
                # Compare representatives after multiplying by the conjugate lead.
                key = tuple(times(a, conj(c[-1])) for a in c)
                assert key not in members
                members.add(key)
                for tick in ((0, 2) if k == 2 else (0, 1, 2)):
                    line = next(rows)
                    assert tuple(map(int, line[:5])) == (k, s, h, {2: 2, 3: 64, 5: 50}[k], tick)
                    assert list(map(int, line[8].split())) == [n for z in c for n in z]
                    centers = disks(c, tick)
                    read = sum(sq(r) < D**2 for r in centers)-k
                    assert read == int(line[5])
                    if not tick:
                        assert read == 0
                        if bounds is None:
                            bounds = class_upper(c, centers)
                        assert len(ref[1]) == 2*k+1
                    outcomes.setdefault(tick, []).append(read)
                    size += 1
            assert bounds == len(members)
            print("Powers before dividing by scale squared", ref[0])
            print("Nonnegative lags before scaling", ref[1])
            print("Winding by tick", outcomes)
        assert next(rows, None) is None
    print("All", size, "rows verified by disjoint root disks. No endpoint zeros.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    check()
    stress()
