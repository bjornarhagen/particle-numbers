"""Uniform finite window on the central crossing of the signed carrier."""
from fractions import Fraction as Q


if __name__=="__main__":
    h=Q(1,50)
    x=9*h*h/64
    weight=36+Q(225,4)*(1+h/3)*Q(9,64)/(1-x)
    assert weight<45
    cost=weight*h*h+Q(261,1600)+1440000*Q(2,10**7)
    assert cost<Q(47,100)
    print("quadratic coefficient, combined error",float(weight),float(cost))
