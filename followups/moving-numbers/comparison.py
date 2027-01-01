"""Compare direct preparation sensing with any full-profile velocity decoder at one scale."""
from fractions import Fraction as Q
from moments import at, phi, prim
from triples import inverse, launch


def direct(side):
    words = [(1,0,0),(0,1,0),(0,0,1)]
    return inverse([[at(launch(w,1,side),t) for w in words]
                    for t in [Q(1,4),Q(1,2),Q(3,4)]])


# t x t: D2 = (1/105N)^2. All competing coefficients vanish through fourth order.
envelope = Q(8,15)**2/(512*105**2*8**4)+Q(43,10**7*8**6)
if __name__ == "__main__":
    for side in (-1,1):
        norms = [sum(map(abs,row)) for row in direct(side)]
        print("sender side, exact row sums at capacity one",side,*norms)
    print("output distance upper coefficient, required gain lower coefficient",
          envelope,float(envelope),float(1/envelope))
    assert at(prim(phi),1)==Q(8,15)
