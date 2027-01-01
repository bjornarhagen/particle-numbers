# From a single encounter to a finite arithmetic program

Experimental · [Packet](PACKET_SHEAR.md) · [Eight tracks](PACKET_CHAIN.md) · [Compiler](packet_program.py) · [Scale tests](packet_scale.py)

**Any finite calculation made from addition, subtraction and multiplication can use one fixed packet reading throughout.** A general construction uses three more tracks for every binary operation. It can need a large internal plane or very accurate initial conditions even when the final answer is small.

## A simple compiler

Number the inputs and the gates in dependency order. Every logical result travels at speed +1. For each gate, append three fresh unit blanks in order.

1. A −1 track copies the left operand by a vertical shift.
2. A second −1 track copies the right operand by a vertical shift.
3. A +1 track receives the two copies in order. Choose up then up, up then down, or across then shear.

Copies allow either order of operand labels and two uses of the same operand, including squaring. With d inputs and k operations the construction uses d+3k tracks and 4k connections. It can be wasteful. The [eight-track example](PACKET_CHAIN.md) can omit several copies.

Number these physical tracks i starting at zero. Put τᵢ=4(i+1) and center each unit-width packet at x=σᵢ(t−τᵢ). All its incoming connections have lower indices and all its outgoing ones higher. Two meetings sharing a track have centers separated by at least two time units. Each meeting lasts at most one unit, even for a deformed cloud. Every driver has finished receiving, every gate sees its two copies in order, and no switches are needed. The last crossing ends before 4(d+3k). The same ordering survives arbitrary changes to each τ of magnitude strictly below 1/2, because the common track's timing cancels when comparing its two meetings.

Induction on complete crossings now proves correctness for the [transport equation](PACKET_SHEAR.md). The tests use 32 seeded seven-gate programs with 25 signed assignments apiece, check every intermediate value, then test six successive squarings. A finite program requires only finite initial squared field norm. We count one fresh packet per track and do not reuse or clear these resources.

## How much room?

For nonnegative densities take h as a bound on both absolute internal coordinates of a blank. For a finished driver j let Lⱼ be the integral in x of the absolute value of its local moment. Any ray passing through part of that driver picks up at most Lⱼ. This number is bounded by the vertical extent of that driver because the total mass is one.

For copying and addition the vertical extents throughout are bounded by h+L₁ and h+L₁+L₂ respectively. Subtraction has the same bound as addition. In multiplication the horizontal extent is at most h+L₁. During the shear the completed horizontal shift already equals a, so vertical extent is at most h+(h+|a|)L₂. These estimates give finite boxes recursively, starting with compact inputs. The maximum over the whole computation matters. Two equal lobes centered at heights 2000 and −2000 encode zero yet can shift a receiver by 1000 before canceling.

## How much precision?

Squaring k times gives x raised to n=2ᵏ. At x=2 the final vertical extent must reach at least 2ⁿ. At x=1 the answer stays one but the derivative is n. A positive initial error of 1/(2n) gives a final error at least 1/2 by the first two binomial terms. An error of 1/(4n) gives less than 1/3 since the sum is bounded by the geometric series with ratio 1/4. This is ordinary arithmetic conditioning and survives a change of representation.

The ideal model assumes exact speeds, completed crossings, fixed geometry, access across each internal cross section and prepared unit blanks. Its generality reflects the supplied gates and wiring. No physical speed or storage benefit follows.
