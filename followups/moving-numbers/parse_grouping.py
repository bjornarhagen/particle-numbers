"""Parse the witness expressions and enumerate shorter trees recursively."""
from math import comb
from hidden_order import hit, A
from grouping_memory import tree
from fibonacci_memory import fibs


def parse(s):
    def sub():
        if next(s)=="A":
            return A
        x,y=sub(),sub()
        assert next(s)==")"
        return hit(x,y)
    result=sub()
    assert next(s,None) is None
    return result


def all_a(n):
    if n==1:
        yield A
    for j in range(1,n):
        for x in all_a(j):
            for y in all_a(n-j):
                yield hit(x,y)


if __name__=="__main__":
    f=fibs(16)
    total=0
    for n in range(3,17):
        targets=set()
        for a in range(f[n-2],2*f[n-2]+1):
            s=tree(n,a)
            assert s.count("A")==n
            x=parse(iter(s))
            assert x==(f[n-1],a,f[n]-a),(n,a,s,x)
            targets.add(x)
            total+=1
        if n<=10:
            actual=list(all_a(n))
            assert len(actual)==comb(2*n-2,n-1)//n
            assert set(actual)==targets
    print("constructed and parsed",total,"all trees at length ten",len(actual))
