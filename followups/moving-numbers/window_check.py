"""Direct sampling on the original coordinate and a deliberate overrun."""
import numpy as np


if __name__=="__main__":
    x=(np.arange(32768)+.5)/16384-1
    d=.25
    worst=0.
    for s in (-.75,-.603,0,.213,.75):
        u=x+s
        h=8/d**3*np.sign(u)*np.maximum(0,np.minimum(abs(u),d-abs(u)))
        worst=max(worst,abs(np.mean(h*(7+2*u))-2))
    assert worst<2e-6
    print("grid comparison below",2e-6)
    u=x+.875
    h=8/d**3*np.sign(u)*np.maximum(0,np.minimum(abs(u),d-abs(u)))
    assert abs(np.mean(h)-2)<1e-9
    print("outside calibrated radius, actual zero, read",round(float(h.mean()),7))
