"""Transport a seeded change through a calculation using a single initial launch."""
from fractions import Fraction as Q
from packet_chain import events
from packet_program import compile_tracks
from twin_views import seed, cross, view


def run(inputs,program,k=0,ell=0,skew=1):
    graph,lookup=compile_tracks(len(inputs),program)
    tracks=[seed(pair,skew*(-1)**j) for j,pair in enumerate(inputs)]
    tracks.extend(seed(skew=skew) for _ in graph[len(inputs):])
    for _,i,j,mode,sign in events(graph):
        tracks[i]=cross(tracks[i],tracks[j],mode,sign,k,ell)
    return tracks[lookup[-1]]


cubic=[("*",0,0),("+",3,1),("-",0,2),("*",4,5)]


def reference(x):
    return (x*x+1)*(x-3)


if __name__=="__main__":
    count=0
    for j in range(-9,10):
        x=Q(j,3)
        for velocity in (-2,0,1):
            for skew in (-3,2):
                inputs=[(x,velocity),(1,0),(3,0)]
                p,q=view(run(inputs,cubic,skew=skew))
                assert p==reference(x)
                assert q==velocity*(3*x*x-6*x+1)
                for step in (Q(-1,4),Q(1,10)):
                    a,b=view(run(inputs,cubic,ell=step,skew=skew))
                    assert a==p and a+step*b==reference(x+step*velocity)
                step=Q(1,5)
                a,b=view(run(inputs,cubic,k=step**2,skew=skew))
                assert a+step*b==reference(x+step*velocity)
                assert a-step*b==reference(x-step*velocity)
                count+=4
    print("complete network runs",count)
    for k,l in [(0,0),(0,Q(1,10)),(Q(1,100),0)]:
        print("at three",k,l,view(run([(3,1),(1,0),(3,0)],cubic,k,l)))
