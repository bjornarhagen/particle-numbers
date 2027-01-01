"""Search every fixed grouping with freely varying inputs using support functions."""
from constant_family import left_states
from integer_memory import ordered
from blind_tables import basis
from mixing_reader import act


def tree_sets(c,n):
    I,A,B=basis(3)
    T=ordered(c)
    out=[[],[{A,B}]]
    for k in range(2,n+1):
        out.append([{act(T,a,b) for a in x for b in y}
                    for j in range(1,k) for x in out[j] for y in out[k-j]])
    return out


if __name__=="__main__":
    for c in (1,2,3,4,6):
        trees=tree_sets(c,8)
        for n in range(1,9):
            best=max(map(len,trees[n]))
            assert best==len(left_states(c,n))
        print("c, trees, maximum at length eight",c,len(trees[8]),best)
