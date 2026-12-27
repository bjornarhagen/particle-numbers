"""511. Correlated derivative bounds and Bernstein integral certificates."""
import csv
from fractions import Fraction as Q
from math import ceil, comb, factorial
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
S = Q("7.853982")
C = Q(".135")
B = 10**9
HEADER = "left right lambda_left lambda_right upper slack control control_slack".split()

# h*10^5, then lambda, mu, nu times 10^9, then (40*x, u*10^9).
WITNESSES = (
    (126316, 1970603612, 713056378, -263926, (
        (0, 12207081),
        (4, 32693311),
        (8, 24984859),
        (12, 35993066),
        (20, 76487477),
        (24, 30146091),
        (60, 1031577066),
        (244, -1062994206),
        (276, -209832515),
        (280, -14532579),
        (284, -92278975),
        (288, -58802206),
        (292, -78930056),
        (296, -67202521),
        (300, -71791202),
        (304, -75194138),
        (308, -64034646),
        (312, -78224253),
    )),
    (127300, 1974818851, 709416197, -1699544, (
        (0, 21150375),
        (5, 30384543),
        (10, 42160424),
        (15, 27220372),
        (20, 47612998),
        (25, 53486653),
        (60, 1032041812),
        (245, -1060403886),
        (275, -128526037),
        (280, -115787332),
        (285, -65625883),
        (290, -103923042),
        (295, -74062181),
        (300, -102844493),
        (305, -68487543),
        (310, -131319974),
    )),
    (130900, 2140414392, 742746095, -1770513, (
        (0, 21786802),
        (10, 108286891),
        (55, 839206777),
        (60, 243327110),
        (245, -1041196172),
        (270, -30070672),
        (275, -187237185),
        (280, -49412564),
        (285, -106502623),
        (290, -88262996),
        (295, -91349815),
        (300, -99731951),
        (305, -75160851),
        (310, -136782821),
    )),
)


def derivative():
    # x=|d|, v=|d'|. Mesh width .001. High x uses v^2 <= .5(.25-x).
    for i in range(150, 250):
        x = Q(i+1, 1000)
        assert (6*x*x-C)**2*Q(250-i, 2000) < Q(".02")**2
    # Below .15 retain the real part of the fourth derivative.
    # Use scale 10^12. The correction (.135-6x^2)v uses the
    # lower x endpoint and upper v endpoint, the real part vice versa.
    den = 10**12
    for i in range(150):
        hi = i+1
        t = hi*17*10**9//16+hi**4
        for j in range(250):
            real = max(0, 3*j*j*10**6-t)
            room = 27*10**10-(135000-6*i*i)*(j+1)*1000
            assert room > 0 and room**2+real**2 > (den//4)**2


def area(coeff, width, depth=0):
    # Cubic in 507, degree 17 here. Bernstein polynomials have
    # equal integrals. Split mixed-sign pieces by de Casteljau.
    if min(coeff) >= 0 or max(coeff) <= 0 or depth == 10:
        return width*sum(map(abs, coeff))/len(coeff)
    start = [coeff[0]]
    end = [coeff[-1]]
    while len(coeff) > 1:
        coeff = [(x+y)/2 for x, y in zip(coeff, coeff[1:])]
        start.append(coeff[0])
        end.append(coeff[-1])
    return area(start, width/2, depth+1)+area(end[::-1], width/2, depth+1)


def integral(terms):
    knots = sorted({Q(0), *(x for x, _, _ in terms)})
    total = Q(0)
    for a, b in zip(knots, knots[1:]):
        # Expand around the right endpoint in r=(b-t)/(b-a).
        powers = [Q(0)]*18
        for x, d, c in terms:
            if x >= b:
                for j in range(d+1):
                    powers[j] += c*comb(d, j)*(x-b)**(d-j)
        pieces = [z*(b-a)**i/comb(17, i) for i, z in enumerate(powers)]
        coeff = [sum(pieces[j]*comb(m, j) for j in range(m+1)) for m in range(18)]
        total += area(coeff, b-a)
    return total


def one(item):
    h0, l, m, n, raw = item
    h = Q(h0, 10**5)
    lam, mu, nu = [Q(x, B) for x in (l, m, n)]
    sites = [(Q(x, 40), Q(z, B)) for x, z in raw]
    assert all(0 <= x <= S for x, z in sites) and lam >= 0
    evaluations = [(3-h, lam/2, 0), (3+h, lam/2, 0)]
    evaluations += [(x, -u, 0) for x, u in sites]
    evaluations += [(3-h, Q(1, 2), -1), (3+h, Q(1, 2), -1),
                    (S, -mu, -1), (S, -nu, 1)]
    penalty = (1+lam)/40000+(abs(mu)+abs(nu))/4000000
    penalty += sum(abs(u) for x, u in sites)/4
    constant = Q(0)
    terms = []
    for x, weight, j in evaluations:
        assert 0 <= x < 8
        constant += weight*{-1: x, 0: 1, 1: 0}[j]
        penalty += abs(weight)*C**8*8**(17-j)/(4*factorial(17-j))
        for r in range(1, 9):
            d = 2*r-j
            terms.append((x, d, weight*C**(r-1)/factorial(d)))
    coefficient = sum(c*x**d for x, d, c in terms)
    penalty += abs(constant)/4+abs(coefficient)*17/64
    mass = integral(terms)
    return [penalty+price*mass for price in (Q(".27"), Q(11, 32)+C/4)]


def results():
    derivative()
    bounds = [one(item) for item in WITNESSES]
    assert Q(WITNESSES[0][0], 10**5) <= Q("3.14159265")*Q("57.9")/144
    assert Q(WITNESSES[-1][0], 10**5) >= Q("3.14159266")*60/144
    for i in range(len(bounds)-1):
        left, l = WITNESSES[i][:2]
        right, r = WITNESSES[i+1][:2]
        step = Q(right-left, 10**5)
        assert step > 0
        charge = step**2*(Q(1, 4)+Q(17*max(l, r), 64*B))/8
        charge += step*abs(l-r)/(16*B)
        row = [left, right, l, r]
        for j in (0, 1):
            peak = max(bounds[i][j]-Q(l, B)*Q(".1078"),
                       bounds[i+1][j]-Q(r, B)*Q(".1078"))
            upper = ceil(B*(peak+charge+Q(".35")/4000000))
            row.extend([upper, 599980000-upper])
        yield row


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with (HERE/"tests.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(results())
    subprocess.run([sys.executable, "-B", str(HERE/"check.py"), "--write"], check=True)
