"""Reapply 59's signed detector at faster offset launches."""
import csv
from contextlib import ExitStack
from itertools import product
from pathlib import Path

import recheck

HERE = Path(__file__).resolve().parent


def main():
    lib,g = recheck.solver(),recheck.radial()
    with ExitStack() as stack:
        def table(name,fields):
            f=stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            w=csv.writer(f,lineterminator="\n")
            w.writerow(fields.split())
            return w
        frames=table("frames"," ".join(recheck.HEADER))
        zeros=table("zeros","case t index x y sign x0 y0 width ar ai br bi cr ci dr di")
        tests=table("tests","case grid h dt end L second left right b contact empty stop back "
                    "side_min opening peak sustained nearest14 miss59 six start6 end6 unresolved final")
        for index,(h,v,b) in enumerate(product((1/8,1/16),(.90,.97),(6,12,18)),1):
            grid=("main" if h==1/8 else "fine",h,h/2,14,48)
            recheck.run(lib,g,index,grid,(-1,v,v,b),frames,zeros,tests)


if __name__=="__main__":
    main()
