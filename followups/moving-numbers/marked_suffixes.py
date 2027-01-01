"""Exhibit a distinguishing continuation for every pair without using the receiver."""
from itertools import product
from length_overlap import totals
from marked_delivery import stream


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def counts(s):
    return tuple(s.count(c) for c in "+-.Z")


def check(n):
    K=2**n
    N=sum(totals(n))
    T=totals(n)[1]
    S=K-1
    a=(T-S)//2
    F="+"*a+"-"*a+"."*(N-T)
    values=[None]+list(range(K))
    valid={}
    for i,j in product(values,repeat=2):
        x=add(stream(n,i,False),stream(n,j,True))
        assert valid.setdefault(x,i==j)==(i==j)
    def outcome(x):
        if x in valid:
            return valid[x]
        if any(all(a<=b for a,b in zip(x,y)) for y in valid):
            return "wait"
        raise AssertionError(x)
    chain="?"*S+F+F+"?"*S
    selected=[]
    for m in range(2*N):
        left,right=chain[:m],chain[m:]
        j=left.count("?")
        for x in range(max(0,j-S),min(j,S+1)+1):
            p=left.replace("?","+",x).replace("?","-")
            suffix=right.replace("?","+",max(0,S-x)).replace("?","-")
            selected.append((m,counts(p),counts(suffix),x<=S))
        if N<=m<=2*N-S:
            selected.append((m,counts("Z"+F[:m-N]),counts(F[m-N:]+"+"*S),False))
    pairs=0
    for i,(m,x,x_tail,a) in enumerate(selected):
        assert outcome(x)=="wait" and outcome(add(x,x_tail))==a
        for k,y,y_tail,b in selected[:i]:
            tail=x_tail if m!=k or a else y_tail
            assert outcome(add(x,tail))!=outcome(add(y,tail))
            pairs+=1
    return len(selected)+2,pairs


if __name__=="__main__":
    for n in (1,2,3):
        print("n, lower bound, distinguished pairs",n,*check(n))
