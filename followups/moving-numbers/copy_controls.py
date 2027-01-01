"""Separate a failed copy from an incorrect answer after uncomputation."""
from fractions import Fraction as Q
from itertools import product
from packet_shear import first, express
from driver_recoil import interact


count=0
for a,b,u,v in product(range(-2,3),range(-2,3),(-1,0,1),(-1,0,1)):
    x,y,z=express(a,1),express(b,-1),[(Q(1),0,0)]
    initial=(x,y,z)
    x,z=interact(x,z,"horizontal",1)
    y,z=interact(y,z,"shear",1)
    z,copy=interact(z,[(Q(1),u,v)],"vertical",1)
    assert first(copy)==a*b+v
    y,z=interact(y,z,"shear",-1)
    x,z=interact(x,z,"horizontal",-1)
    assert ((x,y,z)==initial)==(u==0)
    assert first(z,1)==-u and first(z)==u*b
    count+=1
print("restoration and copy controls",count)
