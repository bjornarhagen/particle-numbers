"""Emit whole packets moving past each other on a four-site ring."""
from hidden_order import hit, I, A
from whole_word import packet, FULL, ROWS, coords


def traverse(x,y,R,collide):
    columns=[]
    for i,a in enumerate(x):
        out=[collide(a,y[(i+d+R)%4]) for d in (0,0,1,2)]
        columns.append(tuple(map(sum,zip(*out))))
    return columns


if __name__=="__main__":
    for op,e,b in ((hit,I,A),(lambda x,y:packet(FULL,x,y),FULL[0][0],FULL[0][1])):
        x=[e]*4
        y=[b,e,e,e]
        for r in range(4):
            z=traverse(traverse(x,y,r,op),y,r,op)
            t=tuple(map(sum,zip(*z)))
            if len(t)==3:
                assert t==(44,20,6)
            else:
                assert coords(ROWS,t)[0]==4*10**2+2*6**2
        print("shared phase, total packet",t)
