"""Uniform integer error budget with separate local height and accumulated area errors."""
from fractions import Fraction as Q
from sender_gap import envelope


def high(F):
    # Independent denominators for the first two corrections. Later terms use
    # just the j=1 factorials and the remaining geometric ratio.
    x=9*F*F/64
    assert 0<=x<1
    return Q(225,4)*x*(Q(1,4)+F/18)/(1-x)


if __name__=="__main__":
    height = Q(15,1000)
    radius = Q(1,10)
    residual = Q(1,50)
    leakage = high(radius+residual)
    c,_=envelope(k=1)
    assert c<Q(29,100)
    reaction = Q(261,1600)
    instrument = Q(288,1000)
    total = height+leakage+reaction+instrument
    print("gain mismatch, moments, reaction, detector, total",*(float(v) for v in
          [height,leakage,reaction,instrument,total]))
    assert total<Q(1,2)
    loss=Q(7,10)
    assert Q(1,2)<loss-reaction and loss+reaction<1
    print("counterexample, lost units",float(loss-reaction),float(loss+reaction))
