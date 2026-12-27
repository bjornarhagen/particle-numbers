"""Check rational phase, wave residual and terminal polygon. Add --replay for full verification."""
import csv
from fractions import Fraction as F
from math import ceil, isqrt, lcm
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
Q = 2**128
SAMPLE = 2**80


def rows(name,keys):
    with (HERE/(name+".csv")).open() as stream:
        table = csv.reader(stream)
        assert next(table)==keys.split()
        for row in table:
            assert len(row)==len(keys.split())
            yield tuple(row)


def ceiling(a):
    return 0 if not a else 1+isqrt(a-1)


def packet(k,rate,S,c,s):
    def coefficient(m):
        if abs(m)==1:
            return F(5*m,2),F(0)
        if abs(m)==2:
            return (c if m>0 else -c),s
        return F(0),F(0)
    pos = [(S*int(m==0),0) for m in range(-k,k+1)]
    vel = []
    for m in range(-k,k+1):
        a,b = coefficient(m)
        u,v = a*S/rate,b*S/rate
        assert u.denominator==v.denominator==1
        vel.append((int(u),int(v)))
    return pos,vel


def product(x,y):
    a,b = x
    c,d = y
    return a*c-b*d,a*d+b*c


def total(terms):
    x,y = zip(*terms)
    return sum(x),sum(y)


def pack(seq,width):
    def part(sign):
        return int.from_bytes(b"".join(max(0,sign*v).to_bytes(width,"little") for v in seq),"little")
    return part(1)-part(-1)


def slab(k,p,H,S,w0,w1):
    # Build |w|² first. The driver multiplies w² by the conjugate instead.
    M = 16*S
    size = 4*(2*k+1)**2*(p+1)**2*M**3
    width = (size.bit_length()+10)//8
    offset = 1<<(8*width-1)
    assert offset>size
    length = 6*k+1
    bias = sum(offset<<(8*width*j) for j in range(length))
    def decode(n):
        b = (n+bias).to_bytes(length*width,"little")
        return [int.from_bytes(b[i:i+width],"little")-offset for i in range(0,len(b),width)]
    direct,adjoint,density = [],[],[]
    def register(row):
        x,y = zip(*row)
        assert max(map(abs,x+y))<=M
        direct.append((pack(x,width),pack(y,width)))
        adjoint.append((pack(x[::-1],width),-pack(y[::-1],width)))

    register(w0)
    register(w1)
    coeff = [w0,w1]
    integral = F(0)
    for j in range(3*p+1):
        if j<=2*p:
            density.append(total(product(direct[a],adjoint[j-a]) for a in range(max(0,j-p),min(p,j)+1)))
        cube = total(product(density[a],direct[j-a]) for a in range(max(0,j-p),min(2*p,j)+1))
        parts = [decode(n) for n in cube]
        following = []
        modulus2 = 0
        factor = 1000*H*H*(j+1)*(j+2)*S*S
        for i,pair in enumerate(zip(*parts,strict=True)):
            m = i-3*k
            local = j<=p and abs(m)<=k
            next_pair = []
            for z,amount in enumerate(pair):
                error = amount*1000
                if local:
                    error += (m*m-1)*1000*S*S*coeff[j][m+k][z]
                    if j<p:
                        error += 61*H*(j+1)*S*S*coeff[j+1][m+k][z]
                    if j<=p-2:
                        quotient,rem = divmod(-error,factor)
                        value = quotient+(rem*2>=factor)
                        error += factor*value
                        assert -factor<2*error<=factor
                        next_pair.append(value)
                modulus2 += error*error
            if next_pair:
                following.append(tuple(next_pair))
        if following:
            assert len(following)==2*k+1
            coeff.append(following)
            register(following)
        integral += F(ceiling(modulus2),j+1)
    assert len(coeff)==p+1
    displacement = []
    derivative = []
    for line in zip(*coeff,strict=True):
        displacement.append(total(line))
        derivative.append(total((i*x,i*y) for i,(x,y) in enumerate(line)))
    height = F(sum(ceiling(x*x+y*y) for row in coeff for x,y in row),S)+F(1,32)
    B = ceil(max(17,3*height**2-17))
    amount = integral*lcm(*range(1,3*p+2))
    assert amount.denominator==1
    return displacement,derivative,int(amount),B


def sample(coef,S,k,z,n):
    # Horner on z^k times the Laurent polynomial, then remove z^k.
    x,y = coef[-1]
    divisor = 1
    for u,v in reversed(coef[:-1]):
        divisor *= n
        a,b = product((x,y),z)
        x,y = a+divisor*u,b+divisor*v
    for _ in range(k):
        x,y = product((x,y),(z[0],-z[1]))
        divisor *= n
    def nearest(x):
        q,r = divmod(x*SAMPLE,divisor*S)
        return q+(2*r>=divisor*S)
    return nearest(x),nearest(y)


def polygon(coef,S,k,P):
    corners = []
    for i in range(4*P):
        quarter,j = divmod(i,P)
        z = (P-j)*(P+j),2*j*P
        for _ in range(quarter):
            z = product(z,(0,1))
        n = P*P+j*j
        assert z[0]**2+z[1]**2==n*n
        corners.append(sample(coef,S,k,z,n))
    low = None
    turns = 0
    for i,(x,y) in enumerate(corners):
        p,q = corners[i-1]
        diff = (p-x)**2+(q-y)**2
        num = p*(p-x)+q*(q-y)
        if num<=0:
            r = F(p*p+q*q)
        elif num>=diff:
            r = F(x*x+y*y)
        else:
            r = p*p+q*q-F(num*num,diff)
        low = r if low is None else min(low,r)
        if (p<0)!=(x<0) and (p*y-q*x)*(p-x)>0:
            turns += 1 if x<0 else -1
    D = F(sum((i-k)**2*ceiling(x*x+y*y) for i,(x,y) in enumerate(coef)),S)
    return D,low/(SAMPLE*SAMPLE),turns


def phase(lam,checks,replay,details):
    attempts,steps,end = checks
    z,n = lam.numerator,lam.denominator
    c,s = (1-lam*lam)/(1+lam*lam),2*lam/(1+lam*lam)
    assert c*c+s*s==1 and 0<=c<=1 and 0<=s<=1
    # Independent products of the spatial harmonics of v and of its derivative.
    waves = {1:(0,F(-5,2)),2:(s,-c),-1:(0,F(5,2)),-2:(s,c)}
    power = {m:x*x+y*y for m,(x,y) in waves.items()}
    assert power=={-2:1,-1:F(25,4),1:F(25,4),2:1}
    derivative = {m:(-m*y,m*x) for m,(x,y) in waves.items()}
    third = total(product(product(x,y),derivative[-i-j])
                  for i,x in derivative.items() for j,y in derivative.items() if -i-j in derivative)
    assert third==(75*c,0)
    for k,p,H,b in ((32,12,32,64),(64,14,32,72),(96,16,64,80),(144,18,64,88)):
        S = (z*z+n*n)*2**b
        pos,vel = packet(k,H,S,c,s)
        header = (lam,k,p,H,b)
        trace = []
        divisor = lcm(*range(1,3*p+2))*1000*S**3*H
        def advance(y,num,lip):
            if lip>=8*H:
                return None
            return ceil((y+F(Q*num,divisor))/(1-F(lip,8*H)))

        def decision(label,status,i,y,P="",second="",low="",winding=""):
            expected = (*header,label,status,i,"" if y is None else y,P,second,low,winding)
            got = next(attempts)
            assert got==tuple(map(str,expected)),(got,expected)

        y = 0
        for i in range(1,3*H//2+1):
            key,degree,tick,amount,cap,printed = next(steps)
            assert (F(key),int(degree),int(tick))==(lam,k,i)
            num,lip = int(amount),int(cap)
            assert num>=0 and lip>=17
            trace.append((num,lip))
            if replay:
                pos,vel,cost,B = slab(k,p,H,S,pos,vel)
                assert (num,lip)==(cost,B),(lam,k,i)
            y = advance(y,num,lip)
            assert printed==("" if y is None else str(y))
            if y is None or 48*y>=Q:
                decision("exact","growth" if y is None else "energy",i,y)
                break
        else:
            coeff = []
            for m in range(-k,k+1):
                key,degree,mode,x,v = next(end)
                assert (F(key),int(degree),int(mode))==(lam,k,m)
                coeff.append((int(x),int(v)))
            if replay:
                assert pos==coeff
            for P in (256,512,1024,2048):
                second,low,winding = polygon(coeff,S,k,P)
                def coverage(label,t,y0):
                    error = F(3*y0,2*Q)+F(1,SAMPLE)+second/(2*P*P)
                    ok = error**2<low
                    decision(label,"covered" if ok else "arc",t,y0,P,second,low,
                             winding if ok else "")
                    return ok
                if not coverage("exact",i,y):
                    continue
                powers = []
                for power in (8,12,16,20,24,32,48,64):
                    val = 2**(128-power)
                    for t,(num,lip) in enumerate(trace,1):
                        val = advance(val,num,lip)
                        if val*48>=Q:
                            decision(power,"energy",t,val)
                            break
                    else:
                        if coverage(power,t,val):
                            powers.append(power)
                if details:
                    print(lam,"wind",winding,"Y",y/Q,"min polygon",float(low)**.5,"powers",powers)
                if lam==1:
                    assert winding==0
                    if powers:
                        k0 = min(powers)
                        near = 1-F(1,2**(k0+2))
                        change = 8*(lam-near)**2/((1+lam**2)*(1+near**2))
                        assert change<F(1,4**k0) and 1-near**2>0
                        if details:
                            print("sign control",near,"wind",winding)
                return winding
    return None


def check(replay,details):
    checks = (rows("attempts","lambda K degree rate bits input status steps Y128 quadrant second distance_squared winding"),
              rows("steps","lambda K step scaled_residual cap Y128"),
              rows("endpoint","lambda K mode real imag"))
    def evaluate(t):
        return phase(t,checks,replay,details)
    a,b = F(0),F(1)
    p,q = evaluate(a),evaluate(b)
    if p is not None and q is not None and p!=q:
        for _ in range(6):
            middle = (a+b)/2
            z = evaluate(middle)
            if z is None:
                break
            if z==p:
                a = middle
            else:
                b,q = middle,z
        assert p!=q and a<b
        print("158 terminal zero bracket",a,b,"windings",p,q)
    assert all(next(t,None) is None for t in checks)
    print("158 verified", "with full residuals" if replay else "conditional on stored steps and coefficients")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    check("--replay" in sys.argv,"--details" in sys.argv)
