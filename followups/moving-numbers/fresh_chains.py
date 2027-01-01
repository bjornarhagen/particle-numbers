"""Check the max-size bound via chains parallel to the final axis."""
from itertools import product
from fresh_reference import capacity, budget


if __name__=="__main__":
    cases=pairs=0
    for d,T in product(range(2,6),range(1,8)):
        chains={}
        shell=set()
        for x in product(range(T+1),repeat=d):
            if sum(x)<=T:
                chains.setdefault(x[:-1],[]).append(x)
                if sum(x)==T:
                    shell.add(x)
        assert {max(chain) for chain in chains.values()}==shell
        assert len(shell)==capacity(d,T)
        assert budget(d,len(shell))==T
        cases+=1
    for n in range(1,9):
        K=2**n
        T=K-1
        for x,y in product(range(K),repeat=2):
            a=x+(T-y)
            b=T-x+y
            assert a+b==2*T and (a%K==T%K)==(x==y)
            pairs+=1
    print("budget checks and comparisons",cases,pairs)
