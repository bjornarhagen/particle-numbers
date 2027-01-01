"""Spacing under A/B replacements and arbitrary deletion."""
from length_overlap import totals
from order_capacity import size, start


def charge(m,L,e,mode):
    gaps=size(m,L)-1
    return {"detect":(e+1)*gaps,"correct":(2*e+1)*gaps,
            "receipt":gaps+2*e*(L-m)}[mode]


def last(m,e,mode):
    L=m-1
    while charge(m,L+1,e,mode)<=totals(m)[1]:
        L+=1
    return L if L>=m else None


def gap(s,a,t,b):
    assert s<=t
    return max(a-b,s-a-t+b)


def spaced(n,z,L,g):
    assert 0<=z<2**n and n<=L and g>=1
    i,T,c=totals(n)
    a=g*(start(n,L)+z)
    assert a<=T
    return i,a,T-a,c


if __name__=="__main__":
    for m in (1,2,3,4,5,6,8,11,12):
        print("minimum, T, clean, detect, correct, receipt",m,totals(m)[1],last(m,0,"correct"),
              *(last(m,1,key) for key in ("detect","correct","receipt")))
    for m,e in ((4,1),(5,1),(6,3),(7,8)):
        L=last(m,e,"correct")
        if L is None:
            continue
        codes=[spaced(n,z,L,2*e+1) for n in range(m,L+1) for z in range(2**n)]
        for j,(_,b,f,_) in enumerate(codes):
            for _,a,g,_ in codes[:j]:
                assert gap(a+g,a,b+f,b)>=2*e+1
        print("correction, words, unordered pairs",e,len(codes),len(codes)*(len(codes)-1)//2)
