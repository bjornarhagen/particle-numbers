"""Recover exponential perspectives from samples inside the level part of the carrier."""
from fractions import Fraction as Q
from math import factorial


def nodes(m,h=Q(1,10)):
    assert m>=3 and m%2 and 0<h<=Q(1,10)
    return [h*Q(2*i-m,m) for i in range(m+1)]


def weights(m,c,delta=Q(1,8)):
    # Functional on ordinary polynomial coefficients of normalized velocity in u.
    assert m>=3 and m%2 and 0<delta<=Q(1,4)
    v=[Q(0)]*(m+1)
    for k in range(m):
        z=sum((-2*c)**j/Q(factorial(j)) for j in range(m-k))
        w=c**k*z
        if k%2:
            v[k+2]=-w*factorial(k+2)/delta**(k+1)
        else:
            v[k]=w*factorial(k)/delta**k
    return v


def tails(m,c,delta=Q(1,8),h=Q(1,10)):
    # Both dropped series are bounded by geometric tails of absolute values.
    b=3*delta*h
    assert abs(c)<m+1
    return (abs(c)**m/factorial(m)/(1-abs(c)/(m+1)),
            b**m/factorial(m)**2/(1-b/Q((m+1)**2)))


def crude(m,c,delta=Q(1,8),h=Q(1,10)):
    # Sum of coefficient one-norms of all equally spaced Lagrange basis polynomials.
    polynomial=(1+h)**m*(Q(m)/h)**m/factorial(m)
    return polynomial*max(map(abs,weights(m,c,delta)))


if __name__=="__main__":
    for c in (Q(1,10),Q(1)):
        for m in (3,5,9,15,25,41,65):
            err,miss=tails(m,c)
            amp=crude(m,c)
            eta=Q(1,factorial(m)**2)
            print("c, order, illustrative noise, error bound",c,m,
                  f"{float(eta):.4g}",f"{float(err+amp*(miss+eta)):.4g}")
