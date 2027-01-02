"""Unit-rate motions and reactions. Keep finite waits at every contact."""
from fractions import Fraction as F
from ring_sign_change import starts
from ring_serial import poisson


def gap_steps(n,d,depth):
    # Multiply twice the I-A contrast by 6^k. Every start is equally likely.
    X={z:[[0]*n for i in range(n)] for z in (-1,1)}
    S=P=[0]*n
    m=1
    for k in range(depth):
        yield sum(X[z][x][y] for z,x,y in starts(n,d)),16*m
        Y={}
        for z,M in X.items():
            A=[[M[i-1][j-1]+M[(i+1)%n][j]+M[i][(j+z)%n]+3*M[i][j]
                for j in range(n)] for i in range(n)]
            for j in range(n):
                A[0][j]+=(S[j]-P[-j] if z==1 else P[j]-S[j])-M[0][j]
                A[j][0]+=(S[j]-P[-j] if z==1 else 0)-M[j][0]
                A[j][j]+=(S[-j]-P[j] if z==1 else 0)-M[j][j]
            Y[z]=A
        X=Y
        a=[S[j-1]+S[(j+1)%n]+4*S[j] for j in range(n)]
        b=[2*P[j-1]+4*P[j] for j in range(n)]
        a[0]+=m-S[0]
        b[0]+=m-P[0]
        S,P=a,b
        m*=6


def windows():
    params=[(j,poisson(j,10**23)) for r in (8,16,32) for j in range(6*r-6,6*r+7)]
    k=max(len(w) for j,(w,v) in params)
    rows=list(gap_steps(32,4,k))
    maximum=max(abs(F(x,y)) for x,y in rows)
    print("largest retained conditional gap",float(maximum))
    for r in (8,16,32):
        low=[]
        high=[]
        for j,(w,v) in params:
            if abs(j-6*r)>6:
                continue
            rem=1-sum(w)/v
            g=F(sum(x*rows[h][0]*6**(k-1-h) for h,x in enumerate(w)),rows[-1][1])/v
            assert rem<F(1,10**16)
            if j==6*r:
                print("center",r,float(g))
            low.append(g-rem)
            high.append(g+rem)
        penalty=F(12,8*(r-1)*36)*maximum+F(1,10**16)
        yield r,min(low)-penalty,max(high)+penalty


if __name__=="__main__":
    for t,lo,hi in windows():
        print(t,float(lo),float(hi))
