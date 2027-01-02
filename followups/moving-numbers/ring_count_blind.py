"""Construct a reader using shortest weight histories with no table access in decoding."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from ring_four_signatures import shortest
from ring_five_needed import tables
from ring_count_decoder import recover


def calibrate(n,measure,p):
    I = range(n)
    q = [[(measure(a,[i])-10)/(2*p) for i in I] for a in I]
    B = [[[None]*n for i in I] for a in I]
    for a in I:
        for i,j in combinations_with_replacement(I,2):
            w = (measure(a,[i,j])-76)/4-p*p*q[a][i]*q[a][j]
            B[a][i][j] = B[a][j][i] = w/p
    def fifth(a,i,j,C):
        L = sum(measure(a,[i,j,k]) for k in C)/len(C)
        r,b = q[a],B[a]
        c = sum(r[k] for k in C)/len(C)
        u,v = (sum(b[z][k] for k in C)/len(C) for z in (i,j))
        single = 12*p**3*r[i]*r[j]*c
        pair = 10*p*p*(r[i]*v+r[j]*u+c*b[i][j])
        return (L-984-single-pair)/(18*p)
    return B,fifth


def experiment(T,p):
    read = shortest(T,p)
    counts = [0]*6
    def measure(a,inputs):
        counts[len(inputs)+2] += 1
        L = 4*read([a],inputs,[a])
        read.clear()
        return L
    return measure,counts


if __name__=="__main__":
    for t in (1,8):
        p = F(2,3)
        measure,counts = experiment(tables(t),p)
        data,fifth = calibrate(10,measure,p)
        answer = list(recover(data,fifth))
        c = next(x for support,_,x in answer if len(support)<10)
        z = 1 if t==1 else 2
        assert abs(c[1]-z/192)<1e-10 and abs(c[2]-1/(192*z))<1e-10
        assert counts[3:]==[100,550,9]
        print(t,counts[3:],"estimated X and Y","%.9f %.9f"%(c[1],c[2]))
