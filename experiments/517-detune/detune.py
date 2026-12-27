"""517. Exact margins and slope bounds for earlier brightness markers."""
import csv
from fractions import Fraction as Q
from math import factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 10**100
GUARD = Q(1, 10**55)
R = Q(5, 2)


def atan(d):
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(82))


PI = Q(floor((16*atan(5)-4*atan(239))*GRID), GRID)
C = 3*PI/80
S = PI*R


def series(t, mode):
    assert abs(t) < 2 and 2**121*GRID < factorial(121)
    y = GRID
    acc = 0
    for j in range(121):
        if mode == "exp":
            acc += y
        elif j % 2 == int(mode == "sin"):
            acc += y*(-1)**(j//2)
        y = floor(y*t/(j+1))
    return Q(acc, GRID)


def cut(x, digits=12):
    scale = 10**digits
    z = floor((x-GUARD)*scale)
    assert z == floor((x+GUARD)*scale)
    return z


def root(x):
    return Q(1+isqrt((x*10**16)//1), 10**8)


def check_profile(a, b, c, u):
    # The exact polynomial factor and 2Q+(x-u)Q' stay positive.
    base = a-abs(b)-abs(c)
    assert 2*base > (1+u)*(abs(b)+2*abs(c))+GUARD
    assert max((x-u)**2*(a+b*x+c) for x in (-1, 1)) < Q(".5")-GUARD
    coeff = [Q(".25")-a*u*u, 2*a*u-b*u*u, 2*b*u-a-c*u*u, 2*c*u-b, -c]

    # Round coefficients to 10^-10. The four polynomials below
    # use at most 4^3+4*3*2 per input coefficient on [-1,1].
    p = [Q(floor(v*10**10), 10**10) for v in coeff]
    d = [j*v for j, v in enumerate(p) if j]
    m = [-j*j*v for j, v in enumerate(p)]
    for j in range(3):
        m[j] += (j+1)*(j+2)*p[j+2]
    md = [j*v for j, v in enumerate(m) if j]
    h = Q(1, 200)
    for i in range(200):
        x = (2*i-199)*h

        def bound(q):
            error = Q(1, 10**7)+h*sum(j*abs(v) for j, v in enumerate(q))
            return error+abs(sum(v*x**j for j, v in enumerate(q)))

        w = root(1-max(0, abs(x)-h)**2)
        z = min(Q(".25"), bound(p))
        v = w*bound(d)/R
        r = bound(m)/(R*R)
        s = w*bound(md)/R**3
        assert z**4+v*v < Q(1, 16)
        assert (3*z*v)**2+(r+z**3)**2 < Q(1, 16)
        assert (z**4+4*z*r+3*v*v)**2+(s+6*z*z*v)**2 < Q(1, 16)


def example(eps):
    beta = PI/2-eps
    u = series(eps, "sin")
    sine = series(eps, "cos")
    B = [beta, sine]
    for j in range(2, 5):
        B.append((u**(j-1)*sine+(j-1)*B[j-2])/j)
    d, f, g = [B[i+2]-2*u*B[i+1]+u*u*B[i] for i in range(3)]
    c = -10*eps
    p, q, r = Q(".5")+u*u, -u, Q(".375")+u*u/2
    det = p*f-d*q
    assert det > Q(".33")
    total, at = Q(".25")-c*r, beta/4+eps/R-c*g
    a = (total*f-at*q)/det
    b = (p*at-d*total)/det
    check_profile(a, b, c, u)
    return a, b, c


def bound(t, stronger):
    assert t > Q("1.28") and S-t > Q("2.68")
    if stronger:
        lam = Q("1.2772585")
        B = (S-t-Q("2.68")+Q("1.5394029")+Q(".1366614"))/4+Q(".110005")
    else:
        lam = Q("1.18")
        B = (S-t-lam)/4+Q(".5488")/4+Q(".29")*Q(".069")
    return t/5+lam/20-Q(".000002")-B


def rows(M):
    eps = PI/M
    beta = PI/2-eps
    t = R*beta
    F = series(-t/2, "exp")
    assert Q("3.90") < t < Q("3.94")
    slack = [min(bound(t, c), bound(S-t, c)) for c in (False, True)]
    floor7, floor9 = [F*R**2*(C-Q(7700, K)) for K in (4*10**6, 4*10**8)]
    lim = F*R**2*C
    test = (M, *map(cut, slack), cut(floor7), cut(floor9), cut(lim), -cut(-lim))

    a, b, c = example(eps)
    n = ((10**7//M)+1)*M-1
    assert n-M < 10**7 <= n
    k = n/R
    cost = F*R**2*(C+7700/k)
    offset = Q(1, 2)-Q(1, M)
    index = (n+1)*offset
    assert index.denominator == 1
    kappa = 1+5*(1-F)/16-(-1+17*t/32-3*(1-F)/4)/2+Q(1, 16)
    reports = []
    for i in (0, 1):
        pair = []
        for s in (0, 1):
            j = index-1+i+s
            raw = (n+2*s)*beta+(2*s-1)*eps-j*PI
            assert raw == PI/2-i*PI
            slope = Q(1-2*s, 4)
            level = kappa+raw**2/8-raw*(2*s/R+slope)/2
            pair.append(F*(1+raw/(2*k)+level/(k*k)))
            assert (R+2*s/k)**2*F*(C+7600/k)+GUARD < cost
        assert abs(pair[0]-pair[1])/2 == F*C/(k*k)
        reports.append(sum(pair)/2)
    assert reports[0] > F+GUARD and reports[1] < F-GUARD
    control = (M, n, cut(a), cut(b), cut(c), *(cut(y, 35) for y in reports), -cut(-cost))
    return test, control


def early_control():
    beta = PI/4
    L = beta/(2*series(beta, "sin"))
    D = L*series(beta, "cos")/R
    cost = Q("6.250001")*series(-R*beta/2, "exp")*(PI*abs(Q(".2")-D)/4+Q(".0000001"))
    z = Q(".223")
    assert (1+Q(1, 10**18))*L/R+GUARD < z < Q(".25")
    v, r, s = [z/R**j for j in (1, 2, 3)]
    assert z**4+v*v < Q(1, 16)
    assert (3*z*v)**2+(r+z**3)**2 < Q(1, 16)
    assert (z**4+4*z*r+3*v*v)**2+(s+6*z*z*v)**2 < Q(1, 16)
    assert cost+GUARD < Q(".1")
    print("M=4 upper coefficient in trillionths", -cut(-cost))


def write(name, labels, data):
    with (HERE/name).open("w", newline="") as out:
        stream = csv.writer(out, lineterminator="\n")
        stream.writerow(labels.split())
        stream.writerows(data)
    print(name, len(data), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    early_control()
    tests, controls = zip(*(rows(2**j) for j in range(13, 8, -1)))
    write("tests.csv", "M short long floor7 floor9 limit_lo limit_hi", tests)
    write("controls.csv", "M n a b c h l cost", controls)
