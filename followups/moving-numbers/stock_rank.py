"""Check exact polynomial detectability on many directions without a Fourier reader."""
from fractions import Fraction as Q
from math import comb


def rank(rows):
    rows=[list(row) for row in rows]
    r=0
    for col in range(len(rows[0])):
        i=next((i for i in range(r,len(rows)) if rows[i][col]),None)
        if i is None: continue
        rows[r],rows[i]=rows[i],rows[r]
        rows[r]=[x/rows[r][col] for x in rows[r]]
        for i in range(r+1,len(rows)):
            if rows[i][col]:
                rows[i]=[x-rows[i][col]*y for x,y in zip(rows[i],rows[r])]
        r+=1
    return r


if __name__=="__main__":
    n=0
    for k in range(2,17):
        m=Q(1,4)+Q(1,2)*(-Q(1,2))**k
        rows=[[m*comb(k,j)*i**j for j in range(k+1)] for i in range(k+1)]
        assert rank(rows)==k+1
        n+=k+1
    print("independent nonlinear polynomial coefficients",n)
    # A symmetric probe is blind to a cubic. An unbalanced two-point probe
    # detects the cubic, but its Fourier magnitude is bounded below by 1/3.
    for p,q,a,b in [(Q(1,2),Q(1,2),1,-1),(Q(1,3),Q(2,3),1,-Q(1,2))]:
        assert p*a+q*b==0
        print("cubic moment, lower spectral bound",p*a**3+q*b**3,abs(p-q))
