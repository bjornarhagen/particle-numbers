"""Exact criterion for two gates that share a uniformly random launch."""
from pair_coverage import profiles


def compatible(m,k):
    n=len(m)
    return all(sum(a*k[(i+shift)%n] for i,a in enumerate(m))==n for shift in range(n))


if __name__=="__main__":
    for n in range(2,6):
        laws=list(profiles(n))
        hits=sum(compatible(a,b) for a in laws for b in laws)
        assert all(compatible(a,a)==(len(set(a))==1) for a in laws)
        print("sites, schedules, pairs passing, both nonuniform",n,len(laws),hits,hits-2*len(laws)+1)
    assert compatible((2,0,2,0),(2,2,0,0))
