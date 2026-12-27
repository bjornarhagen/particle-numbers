"""Audit the delayed quadrature launch at fixed power. Add --replay for full verification."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt, lcm
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
Q = 2**128
CLOCK = 10**15


def rows(name,keys):
    with (HERE/(name+".csv")).open() as stream:
        table = csv.reader(stream)
        assert next(table)==keys.split()
        for row in table:
            assert len(row)==len(keys.split())
            yield tuple(row)


def ceiling(a):
    return 0 if not a else 1+isqrt(a-1)


def packet(k,H,S):
    wave = [(S if m==0 else 0,0) for m in range(-k,k+1)]
    vel = [(0,0)]*(2*k+1)
    for m in (-1,1):
        vel[k+m] = (0,S//H)
        vel[k+2*m] = (0,-S//(2*H))
    return wave,vel


def product(x,y):
    a,b = x
    c,d = y
    return (a*c,b*c) if not d else (a*c-b*d,a*d+b*c)


def total(terms):
    x,y = zip(*terms)
    return sum(x),sum(y)


def pack(seq,width):
    def part(sign):
        return int.from_bytes(b"".join(max(0,sign*v).to_bytes(width,"little") for v in seq),"little")
    return part(1)-part(-1)


def slab(k,p,H,S,w0,w1):
    # Use complex convolution with conjugated, reversed coefficients as in 158.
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
        assert max(map(abs,x+y))<=M and row==row[::-1]
        direct.append((pack(x,width),pack(y,width)))
        adjoint.append((pack(x[::-1],width),-pack(y[::-1],width)))

    register(w0)
    register(w1)
    coeff = [w0,w1]
    integral = F(0)
    U = 0
    for j in range(3*p+1):
        if j<=2*p:
            density.append(total(product(direct[a],adjoint[j-a]) for a in range(max(0,j-p),min(p,j)+1)))
            assert not density[-1][1]
            squared = decode(density[-1][0])
            assert not any(squared[4*k+1:])
            if j==0:
                center = squared[2*k]
            U += sum(map(abs,squared))
        cube = total(product(direct[j-a],density[a]) for a in range(max(0,j-p),min(2*p,j)+1))
        parts = [decode(n) for n in cube]
        following = []
        modulus2 = 0
        factor = 16*H*H*(j+1)*(j+2)*S*S
        for i,pair in enumerate(zip(*parts,strict=True)):
            m = i-3*k
            local = j<=p and abs(m)<=k
            next_pair = []
            for z,amount in enumerate(pair):
                error = amount*16
                if local:
                    error += (m*m-16)*S*S*coeff[j][m+k][z]
                    if j<p:
                        error += 8*H*(j+1)*S*S*coeff[j+1][m+k][z]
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
    amount = integral*lcm(*range(1,3*p+2))
    assert amount.denominator==1
    return (displacement,derivative),(U,max(0,2*center-U),int(amount))


def advance(y,bounds,p,H,S):
    a,b,r = bounds
    assert 0<=b<=a and r>=0
    U,V = F(a,S**2),F(b,S**2)
    if U>36:
        return "amplitude",None
    m,alpha = F(3,2),F(1,4)
    A = 1+alpha**2+m**2
    B = max(A-V+F(1,64),3*(U+F(1,64))-A)
    g = max(0,B/(2*m)-alpha)/(8*H)
    if g>=1:
        return "growth",None
    I = F(r,16*S**3*H*lcm(*range(1,3*p+2)))
    nxt = ceil((y+I*Q)*((1+g)/(1-g))**4)
    return ("ok" if F(nxt,Q)<F(1,4096) else "error"),nxt


def norm(z):
    x,y = z
    return x*x+y*y


def terminal(state,k,H,S):
    pos,vel = state
    coeff = [S*S if i==0 else 0 for i in range(-2*k,2*k+1)]
    imag = [0]*len(coeff)
    for i,x in enumerate(pos):
        for j,(a,b) in enumerate(pos):
            u,v = product(x,(a,-b))
            coeff[2*k+i-j] -= u
            imag[2*k+i-j] -= v
    assert not any(imag)
    J = (F(sum(map(norm,vel))*H**2,S**2)
         +F(sum(m*m*norm(x) for m,x in enumerate(pos,-k)),16*S**2)
         +F(sum(z*z for z in coeff),2*S**4))
    assert 0<=J
    a = J*2**160
    root = isqrt(int(a))
    if root**2<a:
        root += 1
    return J*16*S**4,root


def archive():
    path = HERE.parent/"156-persist"/"attempts.csv"
    if not path.is_file():
        path = HERE/"attempts156.csv"
    with path.open() as stream:
        r = [z for z in csv.DictReader(stream) if z["status"]=="permanent"]
    assert {"exact","32"}<={z["input"] for z in r}
    for z in r:
        assert (int(z["K"]),int(z["degree"]),int(z["bits"]))==(128,16,80)
        assert int(z["step"])==13*int(z["rate"])==208
        assert 0<int(z["Y128"])<Q//4096


def proof():
    pi = F(22,7)
    alpha = F(1,4)
    m = F(3,2)
    assert 1/m**2+8*pi/m<25
    e = F(5,4096)
    assert e*(12+e)<F(1,64)
    assert 1+(alpha/m)**2+(12+e)**2/(2*m*m)<36
    assert 1+alpha**2+m**2==F(53,16)
    # All tested velocity perturbations have initial E<32.
    assert F(5,2)<F("1.582")**2
    assert 4*pi*(F("1.582")+F(1,65536))**2<32
    # Delay and compactness estimates
    R = F(9,2)
    assert 18*3>32 and F("1.4142")**2<2
    assert F("1.4142")*((R**3-8)/3-(R-2))>32
    m = F(11,2)
    A = 1+alpha**2+m**2
    assert A==F(501,16) and abs(A-3*R*R)<A
    assert A/(2*m)-alpha<F("2.6") and 4*pi<F("3.55")**2
    assert 1+(alpha/m)**2+(2*R)**2/(2*m**2)<F("1.54")**2
    assert 8*F("1.54")*F("3.55")<44
    assert F(3,4)/6==F(1,4)-F(1,8) and F(1,2)/6<=F(1,4)
    assert F(1,8)/6==F(1,48) and F(1,4)**2-F(1,32)==F(1,32)


def exp_interval(x):
    total = term = F(1)
    for i in range(1,49):
        term *= x/i
        total += term
    # The remaining terms decrease at least geometrically, ratio < 1/16.
    assert 0<x/49<F(1,16)
    a,b = floor(CLOCK*total),ceil(CLOCK*(total+term/15))
    assert b==a+1
    return a,b


def delays(details):
    log = rows("clocks","n slope100 time base_lo base_hi factor_lo factor_hi loss_lo loss_hi status")
    base = F(13,5)
    f,g = exp_interval(base)
    bound = F(44*CLOCK,2**80)
    fixed_lo,fixed_hi = [bound*F(i,CLOCK)**18 for i in (f,g)]
    gap = F(89*CLOCK,1000)
    assert fixed_hi<gap
    for slope in (88,89):
        A,B = exp_interval(base*slope/100)
        if slope==88:
            assert B<10*CLOCK
        else:
            assert A>10*CLOCK
        for j in range(10):
            n = 2**j
            low = floor(fixed_lo*F(A,10*CLOCK)**n)
            high = ceil(fixed_hi*F(B,10*CLOCK)**n)
            t = 18+F(slope*n,100)
            label = "short" if gap<=low else "pass" if gap>high else "unclear"
            assert next(log)==tuple(map(str,(n,slope,t,f,g,A,B,low,high,label)))
            if details:
                print("clock",n,slope,label,"loss bound",high/CLOCK)
    assert next(log,None) is None


def verify(full,details):
    proof()
    archive()
    delays(details)
    attempts = rows("attempts","id K degree rate bits input step status Y128")
    steps = rows("steps","id step upper lower integral Y128")
    targets = rows("targets","id step J root80 energy_upper passes")
    exact = tolerance = False
    for case,(k,p,H,b) in enumerate([(32,10,8,48),(128,16,16,80)],1):
        S = 2**b
        state = packet(k,H,S)
        history = []
        def record(item,i,label,y):
            row = (case,k,p,H,b,item,i,label,y if y is not None else "")
            assert next(attempts)==tuple(map(str,row))
            if details:
                print("audit",row)

        y = 0
        for i in range(1,24*H+1):
            idx,t,u,v,num,prev = next(steps)
            assert (int(idx),int(t))==(case,i)
            bounds = int(u),int(v),int(num)
            if full:
                state,other = slab(k,p,H,S,*state)
                assert bounds==other,(case,i)
                if not i%H:
                    print("167 full trial",case,"time",i//H,flush=True)
            history.append(bounds)
            label,y = advance(y,bounds,p,H,S)
            assert prev==("" if y is None else str(y))
            if label!="ok":
                record("exact",i,label,y)
                break
            if not i%H and i>=8*H:
                idx,t,J,a,upper,ok = next(targets)
                assert (int(idx),int(t))==(case,i)
                J,a = int(J),int(a)
                assert J>0 and (a-1)**2<F(J*2**160,16*S**4)<=a**2
                if full:
                    assert terminal(state,k,H,S)==(J,a)
                energy = 4*F(22,7)*(F(a,2**80)+F(6,4096))**2
                assert energy==F(upper) and int(ok)==(energy<F(939,1000))
                if details:
                    print("target",i//H,"E",float(energy))
                if int(ok):
                    record("exact",i,"permanent",y)
                    exact = True
                    break
        else:
            record("exact",24*H,"endpoint",y)
        if exact:
            for power in range(16,81,8):
                y = 2**(128-power)
                for t,bounds in enumerate(history,1):
                    label,y = advance(y,bounds,p,H,S)
                    if label!="ok":
                        break
                else:
                    label = "permanent"
                    tolerance |= power==80
                record(power,t,label,y)
            break
    assert all(next(table,None) is None for table in (attempts,steps,targets))
    print("167 full residuals and energy" if full else "167 conditional on stored bounds and J",
          "exact endpoint",exact,"delay witness",tolerance)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
