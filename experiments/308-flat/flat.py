"""308. Sharp separation and finite exposure budgets."""
import csv
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def report(h, delta, tail, a, b):
    s = isqrt(16-tail)
    assert s*s == 16-tail
    length = 2*a+16-max(0,s-2*b)**2
    return h,delta,tail,a,b,length,int(length < 7)


def budgets():
    for tail in (0,7,12,15,16):
        for a in (0,F(1,4),1):
            for j in range(4):
                yield report("", "", tail, a, F(j,4))
    for j in (10,9,8):
        delta = F(1,10**j)
        for k in range(7,12):
            h = F(1,2**k)

            def moment(p):
                return ((3*h/2)**(p+1)-(h/2)**(p+1))/((p+1)*h)
            a = (delta+10**5*moment(4)/24)/moment(2)
            b = 2*(delta+10**6*moment(5)/120)/moment(3)
            yield report(h,delta,0,a,b)


def controls():
    def area(p):
        return sum(F(2*(-1)**k*comb(p,k), 2*k+1) for k in range(p+1))
    H1,H2 = area(8),area(16)
    width = H2/(4*H1**2)
    c = 2/(width*H1)
    mean = 4-c*width*H1/2
    square = 16+width*(c*c*H2-8*c*H1)/2
    for J in (2,4,8,16,32,64):
        yield J,(1-width)/2,F(1,J),F(1,J),mean,square,square-6*mean+9


def flat(n,p):
    # Differentiate the reduced B equation at release, z=0.
    B = F(1,4)
    velocity = F(3,4)*B
    Bzz = -16*B
    acceleration = Bzz-(n*n+p*p+1+16*B*B)*B
    return 2*(velocity**2+B*acceleration)/(B*B)


def save(name, header, rows):
    with (HERE/name).open("w", newline="") as file:
        table = csv.writer(file, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for n,p in ((3,4),(5,12),(19,49)):
        assert flat(n,p) == flat(p,n) == 2*(F(9,16)-18-n*n-p*p)
    assert flat(4,0)-flat(3,0) == -14
    save("budgets.csv","h delta T2 a b L separates",budgets())
    save("controls.csv","J coverage duration phase_turns_bound mean mean_square tail2",controls())
