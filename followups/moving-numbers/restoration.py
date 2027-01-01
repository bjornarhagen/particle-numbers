"""Derivative bounds and finite decoding for two zero-area rotation blocks."""
from fractions import Fraction as Q
from math import comb
from moments import at, lin, mul, prim


def bounds(order):
    d,v = [[Q(1)]],[[Q(1)]]
    for i in range(1,order+1):
        v.append(lin([comb(i-1,j) for j in range(i)],
                     [mul(d[j],v[i-1-j]) for j in range(i)]))
        d.append(prim(lin([comb(i,j) for j in range(i)],
                          [mul(d[j],v[i-j]) for j in range(i)])))
    return d,v


if __name__ == "__main__":
    d,v = bounds(4)
    for i in range(5):
        print(i,"bounds at M=19",at(d[i],19),at(v[i],19))
    assert at(d[4],19)==Q(3391652,3)
    bias = at(d[4],19)/288/16**4
    noise = Q(3,2)*16/64
    assert bias < Q(6,100) and bias+noise < Q(1,2)
    print("bias and noise costs",float(bias),float(noise))
