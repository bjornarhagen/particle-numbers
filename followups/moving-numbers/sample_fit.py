"""Sample four means and fit a complex cubic with a repeated root."""
from random import Random
from cmath import exp


def observe(n,b,rng):
    out=[0j]*4
    for _ in range(n):
        i,j,k=(rng.randrange(2) for _ in range(3))
        v=rng.gauss(0,.8)+b*(i+j-2*k)
        out[i+j+k]+=exp(.25j*v)/n
    return out


def fit(h,t):
    # Illustration only. Score the value and first derivative on a finite grid.
    def score(b):
        z=-exp(-1j*t*b)
        p,q,r,s=h
        return abs(p+z*(q+z*(r+z*s)))+abs(q+z*(2*r+3*z*s))
    return min((j/256 for j in range(-256,257)),key=score)


if __name__=="__main__":
    rng=Random(234)
    for n in (64,1024,16384):
        b=.25
        estimates=[fit(observe(n,b,rng),.25) for j in range(12)]
        assert all(abs(x)<=1 for x in estimates)
        print("sample illustration",n,"mean absolute fit error",
              round(sum(abs(x-b) for x in estimates)/len(estimates),5))
    clean=[1,3,3,1]
    assert fit(clean,.25)==0.
