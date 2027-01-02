"""Turn a correlated sequence of fair signs into a prepared source."""
from fractions import Fraction as F
from math import factorial
from ring_positive_eight import table8, decode
from ring_six_readings import donor


def delta(k,c):
    # Expected q after k contacts, less the value for independent signs
    return F(-c,498500)**(k//2) if k and k%2==0 else F(0)


def response(T,i=7):
    dq = decode((0,0,0,1,0,0,0,0))
    return (sum(a*donor(T,i,j) for j,a in enumerate(dq)),
            sum(a*donor(T,j,i) for j,a in enumerate(dq)))


def source(T,k,c):
    # Keep the last input sign, not the unobserved outcome of a single run.
    if not k:
        return [F(1)]+[F(0)]*7
    now = {i:[F(int(i==j),2) for j in range(8)] for i in (3,4)}
    for _ in range(1,k):
        nxt = {}
        for j in (3,4):
            mix = [(a*(1+c)+b*(1-c))/2 for a,b in zip(now[j],now[7-j])]
            nxt[j] = [sum(a*b for a,b in zip(mix,col)) for col in zip(*T[j])]
        now = nxt
    return [a+b for a,b in zip(now[3],now[4])]


if __name__=="__main__":
    for w in (0,F(1,1000)):
        T = table8(w)
        a,b = response(T)
        for k in range(10):
            base = source(T,k,F(0))
            for c in [F(-1),F(1,2),F(1)]:
                r = source(T,k,c)
                assert sum(r)==1 and min(r)>=0
                assert [x-y for x,y in zip(r,base)]==list(decode((0,0,0,delta(k,c),0,0,0,0)))
        print("w, donor slopes",w,float(a),float(b))
        print("two-contact coefficient gap",float(2*a*(delta(2,1)-delta(2,-1))))
