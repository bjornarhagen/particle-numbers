"""Hold the launch and observer fixed while changing the background by one."""
from itertools import product
from bounded import edge_kick
from polynomial import encode,conventional


def run(a,b,background,delayed=True):
    # Binary input only. Positions at two ticks load a simultaneous free path.
    assert len(a)==len(b) and set(a+b)<={0,1}
    j=len(a)-1
    d=2*j+4
    end=d+2*j+2*(j+1)+3
    w=end+2*j+4
    r=encode(a,-1,d)
    l=encode(b,1,d)
    if not delayed:
        r=[p+i for i,p in enumerate(r)]
        l=[q-i for i,q in enumerate(l)]
    def row(t):
        x=[i*background for i in range(-w,w+1)]
        for k in range(-w,w+1):
            x[k+w]+=sum(k>y-t for y in l)-sum(k<=y+t for y in r)
        return x
    p,x=row(-1),row(0)
    positions=[0]*(2*j+3)
    nonlinear=[0]*(2*j+1)
    for t in range(end+1):
        for u in range(len(positions)):
            positions[u]+=x[w+u-1]
        for k in range(2*j+1):
            h=x[w+k+1]-x[w+k]-background
            if (t-k-d)%2==0:
                nonlinear[k]+=max(0,h-1)
        y=[2*z-u for z,u in zip(x,p)]
        for i in range(2*w):
            f=edge_kick(x[i+1]-x[i],24,20)
            y[i]+=f
            y[i+1]-=f
        p,x=x,y
    gaps=[v-u for u,v in zip(positions,positions[1:])]
    # The linear reader never needs the background as an input.
    return [x-gaps[0] for x in gaps[1:]],nonlinear


def main():
    words=list(product((0,1),repeat=3))
    for delayed,background in product((False,True),(44,45)):
        linear=nonlinear=0
        for a,b in product(words,repeat=2):
            args=a+(0,0,1),b+(0,0,1)
            target=conventional(*args,5)
            raw,height=run(*args,background,delayed)
            linear+=int(raw==[2*u for u in target])
            nonlinear+=int(height==target)
            if background==44:
                assert raw==[0]*11
            if delayed and background==45:
                assert raw==[2*u for u in target]
            if (not delayed and background==44) or (delayed and background==45):
                assert height==target
        print("rank correction",delayed,"spacing",background,
              "linear",linear,"threshold",nonlinear,"of",len(words)**2)


if __name__=="__main__":
    main()
