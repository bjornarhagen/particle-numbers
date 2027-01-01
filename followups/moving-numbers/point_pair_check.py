"""Direct integration of compressed polynomials and the two fourth-order biases."""
from fractions import Fraction as Q
from moments import area, at, lin, mul, phi, prim, response, spatial
from simple_zero import f
from point_pair import M, J, C, difference


if __name__=="__main__":
    g=mul(phi,[Q(1,4)])
    h=mul(phi,[Q(1,2)])
    assert area(g)==area(h)/2==M
    assert area(g,g,g)==C and area(h,h,h)/2==4*C
    mid=Q(1,2)
    assert at(prim(prim(f)),mid)==-Q(1,32)
    broad=at(lin(response(g,g)[1],spatial(f)),mid)
    for e in (Q(1,4),Q(1,64),Q(1,4096)):
        for beta in (-Q(1,8000),-Q(1,4000),Q(0)):
            # In the surviving area and cubic terms, the half-width factor is 1/2.
            p=mul(h,[1+beta*e*e])
            m=area(p)/2
            n=area(p,p,p)/2
            narrow=-(M**3*m+M*m**3)/1536-J*(m*C+M*n)/512
            assert (m-M)*M/(16*e**2)+narrow-broad==difference(e,beta)
    print("two widths and nine exact bias comparisons")
