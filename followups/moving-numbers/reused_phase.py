"""Launch phases and bias, using whole-valued particles in an associative example."""
from pair_coverage import profiles


def gate(x,y,m,R):
    n=len(m)
    return [a*sum(b*m[(j-i-R)%n] for j,b in enumerate(y)) for i,a in enumerate(x)]


if __name__=="__main__":
    total=events=0
    for n in range(2,6):
        for m in profiles(n):
            total+=1
            x=[1]*n
            y=[2]+[1]*(n-1)
            target=n*(n+1)**2
            error=sum((k-1)**2 for k in m)
            flipped=independent=0
            for r in range(n):
                xy=gate(x,y,m,r)
                assert sum(xy)==n*(n+1)
                assert sum(gate(xy,y,m,r))==target+error
                flipped+=sum(gate(x,gate(y,y,m,r),m,r))
                for s in range(n):
                    independent+=sum(gate(xy,y,m,s))
                    events+=1
            assert flipped==n*target and independent==n*n*target
    print("profiles and independent phase pairs",total,events)
