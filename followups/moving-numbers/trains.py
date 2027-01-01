"""Two pulse trains. Predict the outgoing delays before the first crossing."""
from itertools import product
from random import Random
from collision import evolve, read


def predict(right,left):
    """Front first on each side. The caller checks separation."""
    n,m=len(right),len(left)
    if not n or not m:
        return [0]*n,[0]*m
    boundary=[(right[i]-right[i-1])%2 for i in range(n-1,0,-1)]
    boundary.append(int((right[0]-left[0])%2==0))
    boundary.extend((left[j]-left[j-1])%2 for j in range(1,m))
    p=[0]
    for bit in boundary:
        p.append(p[-1]+bit)
    return ([p[n-1-i+m]-p[n-1-i] for i in range(n)],
            [p[j+n]-p[j] for j in range(m)])


def events(right,left):
    """Explicit crossings for comparison, quadratic in the train sizes."""
    a=[x%2 for x in right]
    b=[x%2 for x in left]
    rd=[0]*len(a)
    ld=[0]*len(b)
    for i in range(len(a)):
        for j in range(len(b)):
            if a[i]==b[j]:
                rd[i]+=1
                ld[j]+=1
                a[i]^=1
                b[j]^=1
    return rd,ld


def check(r,l,h=45,detail=False):
    a,b=predict(r,l)
    assert events(r,l)==(a,b)
    assert sum(a)==sum(b)
    t=(l[-1]-r[-1]+len(a)+len(b))//2+5
    rr=[x+t-d for x,d in zip(r,a)]
    ll=[x-t+d for x,d in zip(l,b)]
    assert min(rr)>max(ll)+5
    w=max(abs(i) for i in rr+ll)+t+3
    for tick,x in enumerate(evolve(w,h,r,l,t)):
        pass
    observed=[(i,read(x,h,i)) for i in range(-w+t+1,w-t) if read(x,h,i)]
    expected=sorted((i,1) for i in rr+ll)
    if detail:
        print("launch",r,l,"delays",a,b,"sum on right",sum(a),"final",observed)
    return observed==expected


def main():
    for step in (9,10):
        r=[-5-step*i for i in range(3)]
        l=[5+step*j for j in range(4)]
        assert check(r,l,detail=True)
    count=0
    for phases in product((0,1),repeat=6):
        r=[-6-10*i-phases[i] for i in range(3)]
        l=[6+10*j+phases[j+3] for j in range(3)]
        assert check(r,l)
        count+=1
    print("three against three, all parity patterns",count)
    rng=Random(9507)
    for trial in range(80):
        r=[-rng.randint(5,9)]
        l=[rng.randint(5,9)]
        for i in range(rng.randrange(8)):
            r.append(r[-1]-rng.randint(9,15))
        for j in range(rng.randrange(8)):
            l.append(l[-1]+rng.randint(9,15))
        assert check(r,l,h=(45,48)[trial%2])
    print("80 independent finite chains passed")
    n,m=12000,18000
    a,b=predict([-5-9*i for i in range(n)],[5+9*j for j in range(m)])
    assert a==[m]*n and b==[n]*m
    print("formula only",n,m,"pair events",n*m,"boundary entries",n+m-1)
    # Negative control outside the theorem.
    for step in range(1,6):
        outcomes=[check([-5,-5-step],[5+q,5+q+step]) for q in (0,1)]
        print("short spacing",step,"passes",outcomes)


if __name__=="__main__":
    main()
