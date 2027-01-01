"""Independent integration over the symmetric interval, using sparse centered powers."""
from fractions import Fraction as Q


def integral(k):
    return Q(0) if k%2 else Q(1,2**k*(k+1))


# Expand (1-4u²)²(u³-u/12). G is the integral starting at -1/2.
p = {1:-Q(1,12),3:Q(5,3),5:-Q(28,3),7:16}
G = {k+1:Q(a,k+1) for k,a in p.items()}
G[0] = -sum(a*(-Q(1,2))**k for k,a in G.items())
assert all(sum(a*integral(i+j) for i,a in p.items())==0 for j in range(3))
B = sum(a*b*c*integral(i+j+k) for i,a in p.items()
        for j,b in p.items() for k,c in G.items())
r = 2048
signal = B*Q(2,15)*Q(8,15)/128/r**4
assert signal*r**4==Q(1,871257333375)
assert signal - Q(43,10**7*r**6) > Q(69,10**28)
print("centered integration gives B =",B,"negative edge with margin above 6.9e-27")
