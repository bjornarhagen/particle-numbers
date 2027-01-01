"""Symbol-by-symbol check with a different grouping and literal strings."""
from itertools import product
from whole_word import FULL, decode


def merge(x,y):
    out=[]
    for i in x:
        for j in y:
            for k,m in enumerate(FULL[i][j]):
                out.extend([k]*m)
    return out


if __name__=="__main__":
    for i,j,k in product(range(4),repeat=3):
        assert sorted(merge(merge([i],[j]),[k]))==sorted(merge([i],merge([j],[k])))
    for n in range(1,6):
        for word in product((1,2),repeat=n):
            s=[0]
            for i in reversed(word):
                s=merge([i],s)
            answer=decode(s.count(1)-s.count(2),n)
            assert answer=="".join("IABC"[i] for i in word)
    print("64 triple checks and 62 literal right-associated words")
