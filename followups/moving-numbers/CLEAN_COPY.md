# Keep the answer and restore every working packet

Experimental · [Recoil maps](DRIVER_RECOIL.md) · [Blank requirement](REUSE_LIMIT.md) · [Program tests](clean_copy.py) · [Failure controls](copy_controls.py)

**The internal maps can return every input and working cloud to its original shape while a separate packet keeps the ordinary answer.** This is an implementation of [Bennett's reversible computation method](https://www.dna.caltech.edu/courses/cs191/paperscs191/bennett1973.pdf#page=1). The important assumption is a controller capable of applying the inverse contacts in reverse order.

## Why the copy works despite recoil

Run a [fixed program](PACKET_CAPACITY.md) with [reciprocal internal interactions](DRIVER_RECOIL.md). A contact with sign reversed implements the exact inverse when applied to the current two participants. Save every packet. Once the result packet D has vertical mean p, introduce one fresh unit packet B with both means zero.

Let D drive B by the vertical interaction. Every point of B shifts up by p. The driver recoils by minus B's original horizontal mean. This vanishes **on every driver element**, because every driver element crosses the entire packet and the horizontal coordinate of B stays fixed during that contact. Thus the whole working state is unchanged by copying, even if the original product had a complicated shape. Only the ordinary value was copied.

Set the copy aside. Apply every original contact in reverse order with opposite sign. The complete inverse restores all original internal states by composition, while B keeps its translated shape. For k original contacts the procedure uses 2k+1 complete contacts. It needs the original tracks to survive until the return pass, one initialized answer packet, an order reference and a way to reverse the signed couplings. The result includes the original inputs.

This is a statement about the internal maps in moving coordinates. The original one-way spacetime schedule will not spontaneously make the tracks cross a second time. Routing, switching, work and clock control for a physical return trip are open. No physical erasure of an unknown state is implied.

## Two distinct ways to fail

For a receiving copy with initial means u,v, the copied value is p+v. The source also moves horizontally by −u. Since the inverse of the original program is injective this extra displacement prevents full restoration when u≠0, even if the copied number is correct. In a single product with factors a,b and an original point blank, undoing the shear and translation after copying leaves the original working blank at (−u,bu) instead of the origin. A vertical offset in the copy alone can give the wrong answer despite perfect restoration.

The test generated 120 nine-operation programs with rational inputs, different centered two-lobe blanks, and 36 original contacts per program. It checked all intermediate values, then kept the separate translated answer while exactly restoring all 30 original internal packets in each program. A second check varied the two offsets independently over 225 cases. Reuse without restoration and restoration after a controlled return are different tasks.
