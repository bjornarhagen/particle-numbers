"""344. Shifted wave pairs with equal, calibrated or distant carriers."""
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


U = 1 << 192
SIZES = (2, 3, 4, 5, 8, 12, 16, 24, 32)


def root(k):
    rad = (1+k*k)*U*U
    r = isqrt(rad)
    return r, r+(r*r != rad)


def digits(x, scale=1):
    lo, hi = x
    assert lo <= hi and scale > 0
    a = lo*10**9//scale
    assert a == hi*10**9//scale, ("Unresolved rounding", x, scale)
    return a


def below(x, limit):
    if x[1] < limit:
        return True
    assert x[0] >= limit, ("Unresolved comparison", x, limit)
    return False


def edges():
    # Prefix sums of e(k) = 1/(sqrt(1+k²)+k).
    lower = [0]
    upper = [0]
    for k in range(5*2**14+1):
        a, b = root(k)
        lower.append(lower[-1]+U*U//(b+k*U))
        upper.append(upper[-1]-(-U*U//(a+k*U)))

    def lag(n, k):
        # The endpoints here are in units of 1/(4U).
        p = k+1
        return (lower[p]-lower[p-n]-(upper[p+n]-upper[p]),
                upper[p]-upper[p-n]-(lower[p+n]-lower[p]))

    for power in range(1, 15):
        m = 2**power

        def works(k, adjusted):
            x, y = lag(2*m, k)
            if adjusted:
                u, v = lag(2, k)
                return below((x-v, y-u), 4*U)
            return below((x, y), 2*U)

        minima = []
        for corrected in (False, True):
            a = 2*m-2
            b = 3*m
            assert works(b, corrected)
            while b-a > 1:
                mid = (a+b)//2
                if works(mid, corrected):
                    b = mid
                else:
                    a = mid
            assert works(b, corrected) and (b == 2*m-1 or not works(b-1, corrected))
            assert works(2*m, corrected) == (b <= 2*m)
            minima.append(b)
        sample = [lag(2*m, k) for k in (2*m-1, 2*m, 3*m)]
        assert all(x[0] > y[1] for x, y in zip(sample, sample[1:]))
        assert 0 < sample[2][0] <= sample[2][1] < U
        yield (m, *(digits(t, 4*U) for t in sample), *minima)


def solve(n, g):
    # h[k] is within 2 units on the binary grid. Iterate in the even subspace.
    h = [(g[k+1]+g[abs(k-1)]-2*g[k])//2 for k in range(2*n-1)]
    assert 20*(h[0]-2*h[1]+h[2]-8) > U
    assert 10*(h[1]-2*h[2]+h[3]-8) > U
    matrix = [[h[i]]+[h[abs(i-j)]+h[i+j] for j in range(1, n)]
              for i in range(n)]
    v = [U]*n
    for _ in range(2000):
        residuals = [U*U-sum(c*x for c, x in zip(row, v)) for row in matrix]
        worst = max(map(abs, residuals))
        if worst < (U*U >> 120):
            break
        v = [x+r//U for x, r in zip(v, residuals)]
    else:
        raise ArithmeticError("Unresolved coefficient vector")
    full = v[:0:-1]+v
    # Certify the full residual before bounding the individual coefficients.
    residual = worst+2*sum(map(abs, full))
    pad = -(-20*len(full)*residual//U)
    assert pad*10**20 < U
    return full, pad


def clocks():
    for m in SIZES:
        n = 2*m
        indices = range(1-n, n)
        g = [root(k)[0]-U for k in range(2*n)]
        c, pad = solve(n, g)
        assert all(abs(x) > pad for x in c), "Unresolved sign"
        count = len(c)
        mass = sum(map(abs, c))
        w = mass-count*pad, mass+count*pad
        assert w[0] > (4*m-4)*U and w[1] <= (4*m+220)*U
        assert max(map(abs, c))+pad <= 21*U
        deviations = [abs(x-U) for x in c]
        squared = (sum(max(0, d-pad)**2 for d in deviations),
                   sum((d+pad)**2 for d in deviations))
        assert squared[1] <= 400*U*U

        def signed_sum(d):
            # Each g difference has an error of at most one grid unit.
            center = sum(x*y for x, y in zip(c, d))
            error = pad*sum(map(abs, d))+w[1]
            return center, error

        for k in range(-n, n+1):
            base, err = signed_sum([g[abs(j+k)]-g[abs(j)] for j in indices])
            assert abs(base-k*k*U*U) <= err and 2*err*10**12 < U*U

        denominator = 3*m*m
        peak = [0, 0]
        all_pass = True
        for a in range(1, m+1):
            for b in range(1, m+1):
                differences = [g[abs(j+a+b)]-g[abs(j+a-b)] for j in indices]
                assert differences[n-1-a] == 0
                assert all(abs(z) > 1 for j, z in zip(indices, differences) if j != -a)
                nominal, err = signed_sum(differences)
                target = 4*a*b*U*U
                assert abs(nominal-target) <= err and 2*err*10**12 < 4*U*U
                size = sum(abs(x*y) for x, y in zip(c, differences))
                assert 0 < size-err and size+err <= 2*m*w[0]*U
                peak[0] = max(peak[0], size-err)
                peak[1] = max(peak[1], size+err)
                # Apply both patterns of extreme error to the signed sum.
                for sign in (-1, 1):
                    moved = sum((denominator+sign*(1 if x*y >= 0 else -1))*x*y
                                for x, y in zip(c, differences))
                    assert moved == denominator*nominal+sign*size
                    distance = abs(moved-denominator*target)
                    radius = (denominator+1)*err
                    all_pass &= below((distance-radius, distance+radius),
                                      2*denominator*U*U)
        assert all_pass == below(peak, 2*denominator*U*U)
        safe = tuple(Q(2*m*m*U*U, v) for v in reversed(peak))
        yield (m, count, digits((min(c)-pad, min(c)+pad), U),
               digits((max(c)-pad, max(c)+pad), U), digits(w, U),
               digits(squared, U*U), digits(peak, 4*U*U), digits(safe))


def distant():
    assert Q(404, 100*64)*Q(8, 7)**5 < Q(1, 8)
    scale = 4*U*U
    for m in (*SIZES, 64, 128, 256):
        j = 8*m*m
        if m >= 5:
            assert (root(2)[0]-U)*(4*m-4) > 16*U
        assert 8*(j-2*m) >= 7*j
        c, d = [x*(1+j*j) for x in root(j)]
        assert U*j**3 <= c <= d and 100*d <= 101*U*j**3
        assert 32*d*m**4 < U*(j-2*m)**5
        rates = {k: root(j+k) for k in range(-2*m, 2*m+1)}
        biggest = [0, 0]
        sensitivity = [0, 0]
        safe = [Q(1), Q(1)]
        for a in range(1, m+1):
            for b in range(1, m+1):
                p, q = a+b, a-b
                # The positive shift increases, the negative shift decreases.
                x = c*(rates[p][0]-rates[q][1])
                y = d*(rates[p][1]-rates[q][0])
                v = c*(rates[-q][0]-rates[-p][1])
                w = d*(rates[-q][1]-rates[-p][0])
                assert min(x, v) > 0
                lo, hi = x-w-scale*a*b, y-v-scale*a*b
                error = max(0, lo, -hi), max(hi, -lo)
                assert error[1]*(j-2*m)**5 < 16*c*m**4*U
                assert 8*error[1] < scale
                norm = x+v, y+w
                assert 0 < norm[0] <= norm[1] <= 4*m*c*U
                if a == b == m:
                    assert norm[0] >= 2*m*d*U
                for i in (0, 1):
                    biggest[i] = max(biggest[i], error[i])
                    sensitivity[i] = max(sensitivity[i], norm[i])
                    safe[i] = min(safe[i], Q(scale//2-error[1-i], norm[1-i]))
        relative = Q(sensitivity[0], 4*m*d*U), Q(sensitivity[1], 4*m*c*U)
        yield (m, j, digits((c, d), 8*U), digits(biggest, scale), digits(relative),
               digits(tuple(x*m**7 for x in safe)))


def save(name, columns, rows):
    with Path(__file__).with_name(name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("edges.csv", "M short9 full9 wide9 raw midpoint", edges())
    save("clocks.csv", "M count min9 max9 W9 squared9 A9 scaled9", clocks())
    save("distant.csv", "M J time9 error9 relative9 scaled9", distant())
