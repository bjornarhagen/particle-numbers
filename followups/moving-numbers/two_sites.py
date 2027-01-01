"""Construct the two linear samplers. No training on the input values."""
from math import gcd
from itertools import product
from bounded import edge_kick


def weights(k,p,q,multiply):
    """Map contact-relative times to coefficients on sites -p, 1+q."""
    P,Q=2*p+1,2*q+1
    graph={n:[] for n in range(1,k+1)}
    for n in graph:
        for jump,value in ((P,-n if multiply else 1),
                           (Q,Q-n if multiply else -1)):
            if n>jump:
                graph[n].append((n-jump,value))
                graph[n-jump].append((n,value))
    u={}
    for base in graph:
        if base in u:continue
        todo=[base]
        u[base]=0
        while todo:
            i=todo.pop()
            for j,w in graph[i]:
                if j in u:
                    if u[i]+u[j]!=w:
                        return None
                else:
                    u[j]=w-u[i]
                    todo.append(j)
    for n in range(k+1,2*k+1):
        u[n]=0
    v={n:u[n]+(n if multiply else 0) for n in range(1,2*k+1)}
    for n in range(1,k+1):
        u[n-P]=(0 if multiply else 1)-v[n]
        v[n-Q]=(0 if multiply else -1)-u[n]
    def taps(a,j):
        return {n+j:a.get(n+1,0)-a.get(n,0) for n in range(-2*j,2*k+1)
                if a.get(n+1,0)!=a.get(n,0)}
    return taps(u,p),taps(v,q)


def sample(k,p,q,a,b):
    # Independent free-end simulation, positions normalized only at readout.
    d=max(p,q)+3
    stop=d+2*k+max(p,q)
    w=stop+max(p,q)+5
    def row(t):
        return [8080*(min(b,max(0,i-d+t))-min(a,max(0,1-d+t-i)))
                for i in range(-w,w+1)]
    old,x=row(-1),row(0)
    ans=[0,0]
    taps=[weights(k,p,q,j) for j in (0,1)]
    for t in range(stop+1):
        for j,(l,r) in enumerate(taps):
            ans[j]+=l.get(t-d,0)*x[w-p]+r.get(t-d,0)*x[w+1+q]
        y=[2*z-u for z,u in zip(x,old)]
        for i in range(2*w):
            f=edge_kick(x[i+1]-x[i],24,20)
            y[i]+=f
            y[i+1]-=f
        old,x=x,y
    assert ans==[8080*(a+b),8080*a*b]


def main():
    n=0
    for p,q in product(range(10),repeat=2):
        P,Q=2*p+1,2*q+1
        bound=P+Q-gcd(P,Q)
        for k in range(1,bound+4):
            for op in (0,1):
                assert (weights(k,p,q,op) is not None)==(k<=bound)
                n+=1
    print(n,"schedules or cycle contradictions checked")
    for k,p,q in [(1,0,0),(3,0,1),(5,2,0),(7,1,2),(8,0,4),(9,2,5)]:
        for a,b in product(range(k+1),repeat=2):
            sample(k,p,q,a,b)
        print("capacity",k,"sites",-p,1+q,"passed",(k+1)**2)
    print("example, capacity 3, sum and product taps")
    print(weights(3,0,1,False))
    print(weights(3,0,1,True))


if __name__=="__main__":
    main()
