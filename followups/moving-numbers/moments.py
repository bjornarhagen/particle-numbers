"""Exact polynomials and the five profile coefficients for two incoming multipliers."""
from fractions import Fraction as Q


def mul(*args):
    out = [Q(1)]
    for p in args:
        r = [Q(0)]*(len(out)+len(p)-1)
        for i,v in enumerate(out):
            for j,w in enumerate(p):
                r[i+j] += v*w
        out = r
    return out


def prim(p):
    return [Q(0)]+[Q(v,i+1) for i,v in enumerate(p)]


def area(*args):
    return sum(prim(mul(*args)))


def lin(weights,basis):
    v = [Q(0)]*max(map(len,basis))
    for w,p in zip(weights,basis):
        for i,x in enumerate(p):
            v[i] += w*x
    return v


def at(p,s):
    result = Q(0)
    for v in reversed(p):
        result = result*s+v
    return result


def info(p,offset):
    y = [Q(offset),1]
    return area(p),area(p,y),area(p,y,y),area(p,p,prim(p)),area(p,p,p)


def spatial(f):
    F = prim(f)
    return f,F,prim(F),mul(f,F,F),mul(F,F,F)


def response(g,h):
    m,x,u,b,c = info(g,0)
    n,y,v,d,e = info(h,2)
    t = (m*v+u*n)/2-x*y
    z = m*y-x*n
    return m*n/16, (-(m**3*n+m*n**3)/1536, -(n*b+m*d)/128,
                      -(n*c+m*e)/512, t/512, -z/1536)


phi = [0,0,16,-32,16]
psi = mul(phi,[1,-2])


if __name__ == "__main__":
    lead,coef = response(psi,psi)
    assert lead == 0 and coef[3] == -Q(4,105)**2/512
    assert all(coef[j] == 0 for j in (0,1,2,4))
    assert area(lin(coef,spatial(phi))) == -Q(16,111628125)
    print("balanced pair, fourth-order area",area(lin(coef,spatial(phi))))
    for g in (phi,psi):
        for h in (phi,psi):
            lead,v = response(g,h)
            print("lead and five coefficients",lead,*v)
    for g,h in [(phi,phi),(phi,psi),(psi,phi),(psi,psi)]:
        for center in (-31,Q(3,2),7):
            m,x,u,_,_ = info(g,-center)
            n,y,v,_,_ = info(h,2-center)
            assert ((m*v+n*u)/2-x*y)/512 == response(g,h)[1][3]
            assert -(m*y-n*x)/1536 == response(g,h)[1][4]
    print("12 common origin checks")
