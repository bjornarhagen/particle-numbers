"""Exact example with both regrouping and reversible bookkeeping."""
from hidden_order import A, B, hit
from fibonacci_memory import encode, fold, fibs


if __name__=="__main__":
    for n in (3,6,12):
        x={fold(encode(n,a)) for a in range(fibs(n)[n]+1)}
        same={hit(z,hit(A,B)) for z in x}
        varied={hit(hit(z,A),B) for z in x}
        assert len(same)==1 and len(varied)==len(x)
        kept={(hit(z,hit(A,B)),z[1]) for z in x}
        assert len(kept)==len(x)
        print("n, before, grouped, sequential, with record",n,len(x),len(same),len(varied),len(kept))
