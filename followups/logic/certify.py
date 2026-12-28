"""Continuous winding certificates. Python integers only. Equal quadrant subdivision."""
from math import isqrt
from itertools import product

def scale(z, n):
    return z[0]*n, z[1]*n


def mul(x, y):
    a,b = x
    u,v = y
    return a*u-b*v, b*u+a*v


def add(x,y):
    return x[0]+y[0], x[1]+y[1]


def convolve(x,y):
    out = {}
    for j,u in x.items():
        for k,v in y.items():
            out[j+k] = add(out.get(j+k,(0,0)),mul(u,v))
    return out


def norm(x):
    return x[0]**2+x[1]**2


def upper(c, order):
    return sum(abs(k)**order*(isqrt(norm(z))+1) for k,z in c.items())


def certify(name, coeff, scale0, hundredths, expected, first, second):
    f = {k:mul(v,(0,-1)) if k%2 else v for k,v in coeff.items()}
    assert upper(f,1) <= first*scale0 and upper(f,2) <= second*scale0
    h = max(map(abs,f))
    d = 16384
    count = 0
    prev = None
    for i in range(4*d+1):
        quadrant, j = divmod(i,d)
        rot = [(1,0),(0,1),(-1,0),(0,-1),(1,0)][quadrant]
        num = mul(rot,(d*d-j*j,2*d*j))
        den = d*d+j*j
        assert norm(num) == den**2
        powers = [(1,0)]
        for _ in range(h):
            powers.append(mul(powers[-1],num))
        value = (0,0)
        for k,a in f.items():
            u,v = powers[abs(k)]
            term = mul(a,(u,v if k>=0 else -v))
            value = add(value,scale(term,den**(h-abs(k))))
        # A disk of radius 2*first/d contains each full arc and its chord.
        assert (100*d)**2*norm(value) > ((d*hundredths+200*first)*scale0*den**h)**2
        if prev:
            a,b = prev
            c,e = value
            count += int(b<=0<e and a*e>b*c) - int(e<=0<b and a*e<b*c)
        prev = value
    assert count == expected
    print(name, "turns",count,"modulus >",hundredths,"/ 100  derivative bounds",first,second)


def main():
    for s,h in product((1,-1), repeat=2):
        f = {-2:(24*s,32*s), -1:(0,15*s), 0:(10,0), 1:(0,15*s), 2:(-24*s,32*s)}
        g = {-3:(9*h,12*h), 0:(5,0), 3:(-9*h,12*h)}
        label = "product "+str((s,h))
        cert = {(1,1):-1, (1,-1):2, (-1,1):-2, (-1,-1):1}
        certify(label,convolve(f,g),50,40,cert[s,h],230,900)
        if s == h:
            for k in (14,8):
                # 1 + (k/16) sin x - i cos x. Denominator 32.
                mask = {-1:(0,k-16),0:(32,0),1:(0,-16-k)}
                bit = (1-s)//2
                for name,u,v in [("A",f,10),("B",g,5)]:
                    target = 0 if k==8 and name=="A" else bit
                    tag = f"{name} sign {s} mask {k}/16"
                    certify(tag,convolve(mask,u),32*v,25 if k==14 else 13,
                            target,55,215)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
