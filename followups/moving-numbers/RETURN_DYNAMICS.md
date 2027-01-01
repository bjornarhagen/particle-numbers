# The right energy and the wrong answer

Experimental · [Energy law](RETURN_ENERGY.md) · [Canonical integration](return_dynamics.py) · [Mechanical integration](orbit_force.py)

**Two independent simulations of the same fixed energy law recover six from 2 × 3 when the contacts are separated.** Moving the second driver onto the first driver's starting position gave about −0.311. The approximate energy was conserved to within five millionths in the finest failed run. Checking energy alone would have missed the arithmetic failure.

## A simulation with no scheduled events

Use the [return orbit](RETURN_ORBIT.md) with three unit-mass work elements and one output. The first two work elements carry vertical values 2 and 3. The third starts at the internal origin. The connections are across, shear and one outgoing vertical copy. The harmonic scale is H=20, the work centers are −4,−8,12 and the starting velocities +1,+1,−1. The escaping output has speed two. The [kernel](RETURN_ENERGY.md) vanishes outside half a spatial unit. Change only the second well center and corresponding initial position from −8 to −4 in the overlap control.

The first program evaluates all 16 Hamilton equations and uses classical fourth-order Runge–Kutta steps over one period. It never asks whether a contact completed. The last column is the largest sampled absolute energy drift. Work error means the maximum componentwise distance to the initial state across all work coordinates, including canonical momenta.

| Separation | Steps | Copied value | Work error | Energy drift |
|---|---:|---:|---:|---:|
| 4 | 8,192 | 6.0002374 | 0.00321 | 0.000593 |
| 4 | 16,384 | 6.0000152 | 0.0000975 | 0.0000551 |
| 4 | 32,768 | 6.0000009 | 0.00000275 | 0.00000975 |
| 0 | 8,192 | −0.310824 | 19.111 | 0.00123 |
| 0 | 16,384 | −0.310875 | 19.114 | 0.0000882 |
| 0 | 32,768 | −0.310876 | 19.115 | 0.00000434 |

The separated run has strong interactions. The second driver's canonical momentum departs from the free value by more than 13 and its internal horizontal coordinate moves about two units. Its mechanical momentum can follow the free orbit during these changes because the interaction enters the relation between momentum and velocity.

## A separate force calculation

The second program uses velocities and only the explicit additional force from overlapping contacts. The output blank has horizontal coordinate zero throughout, so its trajectory is free. Write x,y,w for the three work positions, p,q,r for their velocities and u for the target's horizontal coordinate. For the given inputs put F=6u k(x−w) k(y−w). The extra forces are

    F(q−r),    −F(p−r),    F(p−q).

They sum to zero and their total instantaneous power is zero. In the separated case they vanish. With overlap they can transfer momentum without changing total energy. The code uses the three-eighths Runge–Kutta rule with 40,000 steps. It gives 6 to the shown precision and −0.310876095, respectively. The overlapping work state misses its initial value by about 19.115 here too.

The event-free calculation tests a single element per track. The [finite cloud argument](RETURN_MARGIN.md) is analytic under separation. These simulations do not establish a bound on other overlapping configurations or a material way to provide the velocity-dependent couplings.
