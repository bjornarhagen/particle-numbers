"""Enumerate small integer residuals with varying scales and a fixed threat model."""
from itertools import product
from fractions import Fraction as Q
from fresh_test import success


if __name__=="__main__":
    for K in (2,3):
        values=[]
        for a,b,c,d in product(range(-2,3),repeat=4):
            if a or b or c or d:
                values.append(success(((a,b),(c,d)),K))
        assert min(values)==Q(K-1,K)**2
        print("levels, tables, minimum, attaining",K,len(values),min(values),values.count(min(values)))
