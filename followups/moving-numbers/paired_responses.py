"""Sum over actual joint responses. Check independent and opposite references."""
from itertools import product
from fractions import Fraction as F
from coarse_reader import before
from shared_randomness import responses, covariance
from outcome_clock import contacts


if __name__=="__main__":
    cases=0
    for q in (1,2,10,100):
        def read(z):
            return before(z,q)
        for x,y in product(product(range(2),repeat=4),repeat=2):
            a,b=responses(x,read),responses(y,read)
            both=sum(a[i]*b[j] for i in range(2) for j in range(2))/4
            same=sum(a[i]*b[i] for i in range(2))/2
            opposite=sum(a[i]*b[1-i] for i in range(2))/2
            assert both==sum(a)*sum(b)/4
            assert same-both==both-opposite==covariance(x,y,read)
            cases+=1
    print("three reference policies",cases)
    # More balanced inputs need not be better balanced after the hidden meeting.
    def mixed(x):
        rates=list(contacts(x))
        return sum(r for y,r in rates if y[2]*y[3])/sum(r for _,r in rates)
    a,b=mixed((0,0,3,0)),mixed((0,0,2,1))
    assert a==1 and b==F(2,5)
    print("chance of mixed successors from 3B and 2B+C",a,b)
