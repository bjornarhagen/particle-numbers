# Can we avoid the fresh blank?

Experimental · [Motion](PACKET_SHEAR.md) · [Reciprocity](DRIVER_RECOIL.md) · [Inverse check](reuse_limit.py) · [Controls](register_check.py)

**A smooth reversible motion on an open set of states cannot overwrite a fixed linear register with an arbitrary product near two simultaneous zeros.** An unrestricted extra hidden coordinate cannot fix this. A prepared blank changes the hypotheses.

## The differential obstruction

Consider a finite-dimensional state with two freely variable linear readings a,b and arbitrary hidden coordinates. Suppose a smooth reversible device F, with smooth inverse, makes a fixed nonzero linear output P report ab throughout an open neighborhood containing a state with a=b=0. At that state

    d(P∘F)=P dF,     d(ab)=a db+b da=0.

The left side cannot vanish because dF is invertible and P is nonzero. This rules out even one exact product register there. If two independent linear readings are required to become equal everywhere on an open set, their nonzero difference composed with F would likewise have zero derivative everywhere. This second obstruction applies even to a sum.

The same issue arises for a sequence of smooth Hamiltonian maps on finite element coordinates. The proof concerns an open input set, a fixed linear observation and smooth invertibility. A constraint on the initial states, an irreversible process, a nonlinear readout or a discrete alphabet can evade it. No general lower bound on dissipated energy follows.

## Three ways to see the boundary

* **One clean register.** The map (a,b,t)↦(a,b,t+ab) is invertible everywhere. It reports ab on t=0. The old t is physically relevant on the surrounding states. In the [packet receiver](PACKET_SHEAR.md) two initial means are constrained, and the original drivers survive.
* **An already occupied register.** If t is unknown, reading the same output gives t+ab. Clearing or accounting for that state is part of a reusable computation. Accumulation is itself useful if it is the intended operation.
* **A nonzero multiplier.** With canonical pairs (u,v),(z,w), replace them by U=u/w, V=vw, Z=z−uv/w, W=w. The inverse is u=UW, v=V/W, z=Z+UV/W, w=W. The equality U dV+Z dW=u dv+z dw shows preservation of the canonical form. This overwrites v with the correct product while retaining w, even when v=0. Hidden positions can diverge as w approaches zero. This register example supplies a reciprocal explicitly. It is not the original packet transport.

The first check covers 2,058 reversible states and the rejected zero. The second tests the differential identity on 2,058 rational variations and contrasts clean and occupied accumulators. The result explains why a restricted input preparation must be counted in a reversible arithmetic claim. It leaves open how economically a particular physical system could restore such a preparation.
