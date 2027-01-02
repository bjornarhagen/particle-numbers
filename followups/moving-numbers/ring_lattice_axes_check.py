"""Exact witnesses at the same local density and momentum."""
from fractions import Fraction as F
from ring_lattice_state import macro, square, states
from ring_lattice_axes import laws


if __name__=="__main__":
    for full in (False,True):
        cube = {s:law for s,label,law in laws(3,full)}
        plane = {s:law for s,label,law in laws(2,full)}
        assert all(plane[s]==square(s,F(1,2)) for s in states(2))
        a,b = (1,0,1,1,0,0),(1,0,0,0,1,1)
        c,d = (1,1,1,1,0,0),(1,1,0,0,1,1)
        for i,j in ((a,b),(c,d)):
            assert macro(i)==macro(j)
            assert (cube[i]==cube[j])==full
    print("both square laws coincide, both cubic witnesses split under the pair-only rule")
