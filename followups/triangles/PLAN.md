# Before the new runs

The starting points are the previous 256-sample wire test, the
spatial receiver equations and a proposed three-arrow calculation.
The supplied counts are replication targets. The plan records the proposed explanations and tests. It is a local project note without independent preregistration.

## Scope

* Use a marked triangle of nonzero complex samples. The bit is
  its straight-chord winding, restricted to 0 or 1, with exact
  half-turn ties excluded. Require a canonical output, either
  three positive real units or the ordered cube roots of unity.
* Use two directed 3-edge prefix chains, two local copy lines,
  two 3-site carriers and three driven output sites. The detector
  compares the local determinant, selects the faster step and
  reverses negative orientation. Include the seam. Preserve actual
  arrow arrays between gates. Do not compute or pass an intermediate
  bit to either receiver. Use separate validators for predictions.
* Compare early subtraction of site index divided by 3, and late
  subtraction of 1/3 turn at the prefix anchor. Expect late bias
  to preserve arbitrary static directions. The early method can
  introduce an alias on an edge below −1/6 turn. Check ties too.
* Reproduce 197 anchored inputs on the fifteenth-turn grid, 13,993
  early and 38,809 late exact NAND matches, including the proposed
  early failure. Try 77,618 late two-stage cases and 38,809
  four-NAND XORs. Count matches of all three samples. Derive the
  counts by hand and independently verify them. Include rotations,
  irregular angles, repeated directions and shape variations.
* For the finite local implementation use exact integer phase codes,
  no tolerance. A transient tie may hold the affected prefix cell
  until valid. Predict seven complete fair rounds per gate from any
  legal stale state with fixed inputs. Test dependence order,
  reverse order, other fair schedules, broken links, transient ties,
  storage corruption and reuse with no reset. Exercise a ripple
  adder on all 4-bit operands and carry inputs if feasible.
* Try to defeat sustained operation by changing the phase reference
  even at fixed bit. In particular a cut may move from the first to
  the last edge while the chain is reading. Test a coherent stream
  with explicit delays separately from the unclocked gates. Charge
  for copying, any clock and any extra timing assumption.
* Compare to elementary Boolean logic. Seek a smaller special case
  and identify which rules matter only away from equilibrium.
  Restrict any lower bound to a stated wire or summary interface.
* Also test continuous driven relaxation from stale states if useful.
  A fixed common offset of 1/6 turn at an internal receiving port
  should keep settled samples off the cut. Distinguish an argument
  for held sources from a test of a finite time integrator. Refine
  the numerical step at least once. Report failures as well as passes.

All grid and schedule counts are deterministic checks. Do not infer
independent statistical trials, transistor costs, energy savings,
or a self-timed circuit from successful endpoint values.
