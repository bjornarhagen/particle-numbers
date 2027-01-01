"""Reference for a fresh encoder under the same unordered delivery model."""
from math import comb, exp, log1p
from length_overlap import totals
from compare_memory import minimum


def capacity(d,T):
    return comb(T+d-1,d-1)


def budget(d,K):
    low,high=-1,K-1
    assert d>=2
    while high-low>1:
        mid=(low+high)//2
        if capacity(d,mid)<K:
            low=mid
        else:
            high=mid
    return high


def survival(T,loss):
    return exp((2*T)*log1p(-loss))


if __name__=="__main__":
    for n in (1,2,3,4,8,12):
        K=2**n
        T=totals(n)[1]
        S=budget(2,K)
        assert S==K-1<=T
        print("length, budgets for 2/3/4 species, native",n,S,budget(3,K),budget(4,K),T)
        for cost in (S,T):
            states=minimum(cost,K)
            print("states, bits, survival",states,(states-1).bit_length(),
                  format(survival(cost,1e-6),".8g"))
