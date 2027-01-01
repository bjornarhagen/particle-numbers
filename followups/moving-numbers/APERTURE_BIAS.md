# When averaging the same width gives the wrong integer

Experimental · [Single plateau](PLATEAU.md) · [Four equal pulses](FOUR.md) · [Window checks](aperture_bias.py) · [Full evolution](panel_grid.py)

**A wider receiver can turn zero into minus one.** Use the five locations in the single-plateau design. Instead of points, use five uniform averages of half-width 1/16 and keep the point weights. Send (1,0,0) twice. At ε=1/4096 the third reading lies between −0.518 and −0.503, so it rounds to −1. At the same coupling the point version rounds to zero.

This width is much greater than the independent placement budget in the [tolerance result](FLAT_ERROR.md). The example tests a proposed extension of that result. Equal averaging alone does not justify it.

## Why variance matters

On the four active regions F increases at slope one, J has second derivative one and f=1. In the quiet region F is constant, J is linear and f=0. Under a common symmetric window of variance v the changes in J, f F² and F³ are respectively vf/2, vf and 3v fF at the five locations. Here products mean pointwise multiplication before sampling.

The vector fF differs from F only at the last coordinate, where F=13/16. At these five points the last-coordinate indicator is (J−f F²/2−f r²/40)/(13/32), with r=1/16. Thus fF contributes one copy of f F² in the shape basis. The cubic term aliases into the second moment, replacing D₂ by D₂−v D₁. The constant coefficient also changes at fourth order. D₁ itself is unchanged at the retained order.

For two ordinary ones the limiting error in the third reading is −392v. With v=(1/16)²/3 this is −49/96. The [exact check](aperture_bias.py) integrates the retained shapes and adds a continuum tail radius below 0.00713 using the [unit carrier bound](FLAT_ERROR.md). Adding back 196v times the measured normalized first separation moment removes the limiting bias when the width is known.

A separate simulation splits the carrier domain at its changes of shape. At ε=1/32 the computed third reading changed from approximately 0.00129 for points to −0.50911 for the widest average at degree 18. This check uses a different coupling and gives numerical evidence only. The [four-bump design](FOUR.md) avoids this particular effect by sampling only the flat tops.
