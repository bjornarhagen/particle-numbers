"""All issue orders, all combinations of carries and all bit reservation orders."""
from itertools import permutations
from functools import lru_cache
from merge_detector import levels, moves, value


def test(T,order):
    @lru_cache(None)
    def visit(bank,h,unissued):
        spent=sum(1<<j for j in order[:h])
        assert value(bank)+spent+unissued==T
        if h==len(order):
            assert not any(bank) and not unissued
        n=0
        for b,i in moves((bank,h),order):
            visit(b,i,unissued)
            n+=1
        for j in range(len(bank)):
            if unissued>=1<<j:
                b=bank[:j]+(bank[j]+1,)+bank[j+1:]
                visit(b,h,unissued-(1<<j))
                n+=1
        assert bool(n)==(h<len(order))
    visit((0,)*T.bit_length(),0,T)
    return visit.cache_info().currsize


if __name__=="__main__":
    count=sum(test(T,order) for T in range(1,33) for order in permutations(levels(T)))
    print("reachable monitor states across all target bit orders",count)
