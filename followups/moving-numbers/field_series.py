"""Integrate the field equations as sparse bivariate polynomials, one slot at a time."""
from fractions import Fraction as Q
from moments import phi, psi, lin, mul, response, spatial


def merge(*terms):
    result = {}
    for p in terms:
        for k,v in p.items():
            result[k] = result.get(k,0)+v
    return {i:v for i,v in result.items() if v}


def prod(a,b):
    out = {}
    for (i,j),v in a.items():
        for (k,l),w in b.items():
            key = i+k,j+l
            out[key] = out.get(key,0)+v*w
    return {k:v for k,v in out.items() if v}


def dy(p):
    return {(i,j-1):j*v for (i,j),v in p.items() if j}


def ds(p):
    return {(i-1,j):i*v for (i,j),v in p.items() if i}


def neg(p):
    return {i:-v for i,v in p.items()}


def dx(p):
    return merge(dy(p),neg(ds(p)))


def right(p):
    return merge(*[{(i,0):v} for (i,j),v in p.items()])


def vertical(a):
    return {(0,i):Q(v) for i,v in enumerate(a) if v}


def horizontal(a):
    return {(i,0):Q(v) for i,v in enumerate(a) if v}


def wave(source,previous):
    interior = {(i+1,j+1):Q(v,4*(i+1)*(j+1)) for (i,j),v in source.items()}
    return merge(interior,right(previous))


def solve(f,g,h):
    # Order-one detector, order-two responses, order-three detector, final order four.
    w,v,u,d,r,z = [{} for _ in range(6)]
    inc = horizontal(f)
    for G,H in ((vertical(g),{}),({},{}),({},vertical(h))):
        w = wave(prod(inc,G),w)
        v = wave(prod(w,inc),v)
        u = wave(neg(dx(prod(w,G))),u)
        d = wave(prod(H,dx(w)),d)
        q = merge(dx(u),neg(prod(w,G)))
        r = wave(merge(prod(v,inc),prod(G,q),neg(dx(prod(d,H)))),r)
        z = wave(prod(H,merge(dx(r),neg(prod(d,H)))),z)
    # After y=3 both final sources vanish through degree four.
    assert not right(dy(d)) and not right(dy(z))
    return neg(ds(right(d))), neg(ds(right(z)))


if __name__ == "__main__":
    for f,g,h in [(phi,phi,phi),(phi,psi,psi),(psi,phi,psi),(psi,psi,phi),
                  (mul(phi,[2,0,-1]),mul(psi,[-1,2]),mul(phi,[-1,0,0,3]))]:
        u,v = solve(f,g,h)
        a,b = response(g,h)
        assert u==horizontal([a*x for x in f])
        assert v==horizontal(lin(b,spatial(f)))
        print("exact nonzero coefficients in p2 at powers two and four",len(u),len(v))
