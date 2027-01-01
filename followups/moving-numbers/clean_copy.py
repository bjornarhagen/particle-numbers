"""Keep a fresh answer and undo every internal operation in reverse order."""
from random import Random
from fractions import Fraction as F
from packet_program import compile_tracks
from packet_chain import events
from packet_shear import first, express
from driver_recoil import interact

r=Random(20270101)
changes=0
for repeat in range(120):
    program=[(r.choice("+-*"),r.randrange(k),r.randrange(k)) for k in range(3,12)]
    values=[F(r.randrange(-9,10),7) for i in range(3)]
    graph,labels=compile_tracks(3,program)
    for op,a,b in program:
        x,y=values[a],values[b]
        values.append({'+':x+y,'-':x-y,'*':x*y}[op])
    fields=[express(v,r.randrange(-3,4)) for v in values[:3]]
    for k in range(len(graph)-3):
        a,b=F(r.randrange(-5,6),11),F(r.randrange(-5,6),11)
        fields.append([(F(2,5),3*a,3*b),(F(3,5),-2*a,-2*b)])
    start=list(fields)
    order=events(graph)
    for _,i,j,mode,s in order:
        fields[j],fields[i]=interact(fields[j],fields[i],mode,s)
    assert [first(fields[k]) for k in labels]==values
    changes+=sum(fields[k]!=start[k] for k in range(3,len(fields)))
    src=labels[-1]
    before=fields[src]
    extra=[(F(1,3),-2,1),(F(2,3),1,F(-1,2))]
    fields[src],answer=interact(fields[src],extra,"vertical",1)
    assert fields[src]==before and first(answer)==values[-1]
    assert answer==[(m,u,v+values[-1]) for m,u,v in extra]
    for _,i,j,mode,s in reversed(order):
        fields[j],fields[i]=interact(fields[j],fields[i],mode,-s)
    assert fields==start
print("Recoil programs reversed exactly",repeat+1,"values per program",len(values),"changed work packets",changes)
