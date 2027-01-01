"""Transport all four blank lobes past individual input lobes in chronological order."""
from fractions import Fraction as Q
from itertools import product
from packet_chain import graph


def run(values,spacing=4):
    # Each point has unit weight 1/4. The first entry is propagation offset.
    grid=[Q(2*j-3,8) for j in range(4)]
    cells=[[[s,s,v-2*s] for s in grid] for v in values]
    cells+=[[[s,s,2*s] for s in grid] for _ in range(len(graph)-len(values))]
    crossing=[]
    for i,(v,wires) in enumerate(graph):
        for j,axis,sign in wires:
            for k,s in enumerate(grid):
                for l,r in enumerate(grid):
                    t=(spacing*(i+j+2)+v*(r-s))/2
                    xi=v*(t-spacing*(i+1))+s
                    assert xi==-v*(t-spacing*(j+1))+r
                    crossing.append((t,i,k,j,l,axis,sign))
    occupied=set()
    for t,i,k,j,l,axis,sign in sorted(crossing):
        assert (t,i,k) not in occupied and (t,j,l) not in occupied
        occupied.update(((t,i,k),(t,j,l)))
        row=cells[i][k]
        force=sign*cells[j][l][2]/4
        if axis=="vertical":
            row[2]+=force
        elif axis=="horizontal":
            row[1]+=force
        else:
            row[2]+=force*row[1]
    return sum(z[2] for z in cells[-1])/4


if __name__=="__main__":
    failed=[]
    for a,b,c in product((-2,0,3),repeat=3):
        target=a*a-b*b+c
        assert run((a,b,c))==target
        # Close distinct centers, causing overlap of encounters.
        val=run((a,b,c),Q(1,11))
        if val!=target:
            failed.append(((a,b,c),val,target))
    print("independent ordered crossings, compressed failures",27,len(failed))
    print("first counterexample",failed[0])
