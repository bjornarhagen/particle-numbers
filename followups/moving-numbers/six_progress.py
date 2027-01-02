"""Test all intermediate progress vectors on small samples."""
from itertools import product
from six_receiver import mass, tests


if __name__=="__main__":
    cases=0
    for x in product(range(3),repeat=4):
        W=mass(x)
        for i,a,b,q in product(*tests(x)):
            s=2*i+6*a+3*b+3*q
            assert s<=2*W
            if s==2*W:
                assert (i,a,b,(q-2*a-3*b)//10)==x
            cases+=1
    print("four-way progress tuples",cases)
