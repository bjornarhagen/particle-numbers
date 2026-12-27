"""A fixed-power phase sweep in the continuum wave. Use python run.py 158."""
import csv
from fractions import Fraction as F
from math import isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
LADDER = ((32,12,32,64),(64,14,32,72),(96,16,64,80),(144,18,64,88))
POWERS = (8,12,16,20,24,32,48,64)
LEDGER = 1 << 128
POINT = 1 << 80
ATTEMPT = ("lambda K degree rate bits input status steps Y128 quadrant "
           "second distance_squared winding")
STEP = "lambda K step scaled_residual cap Y128"
END = "lambda K mode real imag"


def write(label,header,rows):
    with (HERE/(label+".csv")).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def ceiling(n):
    y = isqrt(n)
    return y+int(y*y<n)


def start(lam,k,rate,bits):
    a,q = lam.numerator,lam.denominator
    scale = (a*a+q*q)<<bits
    pos = [(0,0)]*(2*k+1)
    vel = pos.copy()
    pos[k] = scale,0
    for sign in (-1,1):
        vel[k+sign] = sign*5*scale//(2*rate),0
        vel[k+2*sign] = sign*(q*q-a*a)*(1<<bits)//rate,2*a*q*(1<<bits)//rate
    return pos,vel,scale


def convolution(x,y,total):
    # Gauss's three-product formula on signed packed rows.
    a,b = x
    c,d = y
    p = a*c
    q = b*d
    return total[0]+p-q,total[1]+(a+b)*(c+d)-p-q


def slab(k,p,rate,S,first,speed):
    # One coefficient of the complex cubic has four signed real terms
    # per pair of time-frequency indices. No digit may overflow its half.
    cap = 16*S
    maximum = 4*((p+1)*(2*k+1))**2*cap**3
    width = (maximum.bit_length()+8)//8
    unit = 1 << (8*width)
    bias = int.from_bytes((unit//2).to_bytes(width,"little")*(6*k+1),"little")
    def unpack(packed):
        buf = (packed+bias).to_bytes(width*(6*k+1),"little")
        return [1000*(int.from_bytes(buf[i:i+width],"little")-unit//2)
                for i in range(0,len(buf),width)]

    coeff,packed,star,square = [],[],[],[]
    def register(row):
        if any(abs(x)>cap or abs(y)>cap for x,y in row):
            raise ArithmeticError("coefficient packing budget exceeded")
        def code(values):
            return sum(v<<(i*8*width) for i,v in enumerate(values))
        real,imag = zip(*row)
        coeff.append(row)
        packed.append((code(real),code(imag)))
        star.append((code(reversed(real)),-code(reversed(imag))))

    register(first)
    register(speed)
    divisor = lcm(*range(1,3*p+2))
    integral = 0
    for j in range(3*p+1):
        if j<=2*p:
            pair = (0,0)
            for i in range(max(0,j-p),(j+1)//2):
                pair = convolution(packed[i],packed[j-i],pair)
            pair = 2*pair[0],2*pair[1]
            if j%2==0:
                pair = convolution(packed[j//2],packed[j//2],pair)
            square.append(pair)
        cube = (0,0)
        for i in range(max(0,j-2*p),min(p,j)+1):
            cube = convolution(star[i],square[j-i],cube)
        rx,ry = map(unpack,cube)
        if j<=p:
            next_row = []
            den = S*S*1000*rate*rate*(j+1)*(j+2)
            for i,(x,y) in enumerate(coeff[j]):
                z = i+2*k
                u,v = coeff[j+1][i] if j<p else (0,0)
                scale = 1000*((i-k)**2-1)
                drag = 61*rate*(j+1)
                rx[z] += S*S*(scale*x+drag*u)
                ry[z] += S*S*(scale*y+drag*v)
                if j+2<=p:
                    a,b = (den//2-rx[z])//den,(den//2-ry[z])//den
                    rx[z] += den*a
                    ry[z] += den*b
                    next_row.append((a,b))
            if next_row:
                register(next_row)
        norm = sum(x*x+y*y for x,y in zip(rx,ry,strict=True))
        integral += ceiling(norm)*(divisor//(j+1))
    M = S//32+sum(ceiling(x*x+y*y) for row in coeff for x,y in row)
    B = max(17,(3*M*M+S*S-1)//(S*S)-17)
    def ends(column):
        x,y = zip(*column)
        return (sum(x),sum(y)),(sum(i*v for i,v in enumerate(x)),sum(i*v for i,v in enumerate(y)))
    pos,vel = zip(*(ends(col) for col in zip(*coeff)))
    return pos,vel,integral,B


def advance(previous,total,B,H,den):
    if B>=8*H:
        return None
    numerator = 8*H*(previous*den+total*LEDGER)
    return -(-numerator//((8*H-B)*den))


def nearest(a,b):
    return (2*a+b)//(2*b)


def vertex(coeff,k,x,y,den,S):
    real,imag = coeff[k]
    a,b = 1,0
    for m in range(1,k+1):
        r,s = coeff[k+m]
        u,v = coeff[k-m]
        a,b = x*a-y*b,y*a+x*b
        real = den*real+a*(r+u)+b*(v-s)
        imag = den*imag+a*(s+v)+b*(r-u)
    bottom = den**k*S
    return nearest(real*POINT,bottom),nearest(imag*POINT,bottom)


def polygon(coeff,k,S,P):
    points = []
    for quadrant in range(4):
        for j in range(P):
            x,y = P*P-j*j,2*P*j
            x,y = ((x,y),(-y,x),(-x,-y),(y,-x))[quadrant]
            points.append(vertex(coeff,k,x,y,P*P+j*j,S))
    low = None
    count = 0
    for (x,y),(a,b) in zip(points,points[1:]+points[:1],strict=True):
        cross = x*b-y*a
        dot = x*a+y*b
        sq = min(x*x+y*y,a*a+b*b)
        radius2 = F(cross*cross,(x-a)**2+(y-b)**2) if dot<sq else F(sq)
        low = radius2 if low is None else min(low,radius2)
        count += int(y<=0<b and cross>0)-int(b<=0<y and cross<0)
    second = F(sum(m*m*ceiling(x*x+y*y) for m,(x,y) in enumerate(coeff,-k)),S)
    return second,low/(POINT*POINT),count


def accepted(bound,P,second,dist2):
    return dist2>(F(3*bound,2*LEDGER)+second/(2*P*P)+F(1,POINT))**2


def evaluate(lam,states):
    attempts,steps,terminal = states
    for k,degree,H,bits in LADDER:
        pos,speed,scale = start(lam,k,H,bits)
        reference = lam,k,degree,H,bits
        den = 1000*scale**3*H*lcm(*range(1,3*degree+2))
        trace = []
        bound = 0
        print("158",lam,"K",k,flush=True)
        for i in range(1,3*H//2+1):
            pos,speed,total,B = slab(k,degree,H,scale,pos,speed)
            trace.append((total,B))
            bound = advance(bound,total,B,H,den)
            steps.append((lam,k,i,total,B,bound))
            if bound is None or 48*bound>=LEDGER:
                status = "growth" if bound is None else "energy"
                attempts.append((*reference,"exact",status,i,bound,"","","",""))
                break
        else:
            terminal.extend((lam,k,m,*v) for m,v in enumerate(pos,-k))
            for P in (256,512,1024,2048):
                second,dist2,winding = polygon(pos,k,scale,P)
                good = accepted(bound,P,second,dist2)
                attempts.append((*reference,"exact","covered" if good else "arc",i,bound,
                                 P,second,dist2,winding if good else ""))
                if not good:
                    continue
                for power in POWERS:
                    y = LEDGER>>power
                    for t,(total,B) in enumerate(trace,1):
                        y = advance(y,total,B,H,den)
                        if 48*y>=LEDGER:
                            attempts.append((*reference,power,"energy",t,y,"","","",""))
                            break
                    else:
                        ok = accepted(y,P,second,dist2)
                        attempts.append((*reference,power,"covered" if ok else "arc",t,y,
                                         P,second,dist2,winding if ok else ""))
                print("158",lam,"covered",winding,"P",P,flush=True)
                return winding
    return None


def main():
    states = [],[],[]
    lo,hi = F(0),F(1)
    left,right = evaluate(lo,states),evaluate(hi,states)
    if left is not None and right is not None and left!=right:
        for _ in range(6):
            x = (lo+hi)/2
            mid = evaluate(x,states)
            if mid is None:
                break
            if mid!=left:
                hi,right = x,mid
            else:
                lo = x
        print("158 terminal zero between",lo,hi,flush=True)
    for name,header,rows in zip(("attempts","steps","endpoint"),(ATTEMPT,STEP,END),states,strict=True):
        write(name,header,rows)


if __name__=="__main__":
    main()
