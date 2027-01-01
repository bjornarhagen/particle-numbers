"""Table control. Standard library only."""
from itertools import product
from random import Random
from bounded import edge_kick

VAL=(-1,0,0,1)
LABELS=(-2,-1,0,1,2)
OPS=tuple(product(("+","*"),VAL))
IDLE=(1,1)
ORDINARY=[[x+y if op=="+" else x*y for op,y in OPS] for x in VAL]


def signal(seq,k,port,index):
    def bit(t):
        return int((seq[t] if t>=0 else IDLE)[port]==index)
    q,r,s,t,u=map(bit,range(k-2,k+3))
    return s,r-2*s+t,q-4*r+6*s-4*t+u


def prepare(table):
    start=[int(table[IDLE[0]][IDLE[1]]==i) for i in LABELS]
    edges=[]
    banks=[]
    for delay,sign in ((0,1),(1,-1),(1,-1),(2,1)):
        def site(q):
            start.append(sign*q+(1-sign)//2)
            return len(start)-1
        rows=[int(i==IDLE[0]) for i in range(len(VAL))]
        cols=[int(j==IDLE[1]) for j in range(len(OPS))]
        u=[site(1+2*a) for a in rows]
        v=[site(1+7*b) for b in cols]
        s=[site(4*a-1) for a in rows]
        mix=[]
        for i,a in enumerate(rows):
            for j,b in enumerate(cols):
                x=site(2*(a+b))
                mix.append(x)
                out=LABELS.index(table[i][j])
                edges.extend((x,r) for r in (u[i],v[j],s[i],out))
        banks.append((delay,sign,u,v,s,mix))
    return start,edges,banks


def run(table,seq):
    start,edges,banks=prepare(table)
    x=p=start
    history=[]
    for t in range(len(seq)):
        y=[2*q-w for q,w in zip(x,p)]
        for d,sign,u,v,s,mix in banks:
            k=t-2-d
            for i in range(len(u)):
                a,g,f=signal(seq,k,0,i)
                y[u[i]]+=sign*(2*(1+len(v))*g+10*f)
                y[s[i]]+=sign*(4*g+a-1)
            for j in range(len(v)):
                b,g,f=signal(seq,k,1,j)
                y[v[j]]+=sign*((7+2*len(u))*g+10*f+len(u)*b)
        for i,j in edges:
            f=edge_kick(x[i]-x[j],24,20)
            y[i]-=f
            y[j]+=f
        p,x=x,y
        i,j=seq[t-2] if t>=2 else IDLE
        assert x[:5]==[int(table[i][j]==w) for w in LABELS]
        mix=banks[1][-1]
        assert x[mix[len(OPS)*i+j]]==-3
        history.append((sum(a*b for a,b in zip(LABELS,x[:5])),x[mix[9]]))
    assert p==x==start
    return history


def main():
    alphabet=list(product(range(4),range(8)))
    seq=[a for word in product(alphabet,repeat=2) for a in word]
    rng=Random(9107)
    seq.extend(rng.choice(alphabet) for _ in range(300))
    seq.extend([IDLE]*10)
    alt=[[rng.choice(LABELS) for _ in OPS] for _ in VAL]
    for name,table in [("arithmetic",ORDINARY),("arbitrary",alt)]:
        start,edges,banks=prepare(table)
        run(table,seq)
        print(name,"sites",len(start),"links",len(edges),"jobs",len(seq)-10)
    changed=[row[:] for row in ORDINARY]
    changed[2][1]=1
    for table in (ORDINARY,changed):
        pair=run(table,[(1,1),(2,1)]+[IDLE]*10)[2:4]
        print("ordinary and secondary readings",pair)
        assert pair[0]==(0,-3) and pair[1]==(table[2][1],-1)


if __name__=="__main__":
    main()
