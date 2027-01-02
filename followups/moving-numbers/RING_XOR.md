# Can a second reaction use an answer that weighs one?

Experimental · [Ring rules](RING_WALK.md) · [Verifier](ring_xor.py) · [Control](ring_xor_check.py)

**The parity of a collection of light particles is already a reusable value in the table.** Call I zero and A one in a separate binary reading. II and AA give I. IA and AI give A. In programmer terms each encounter computes XOR. The ordinary positive weight gives one in every case.

After all the lights in a nonempty group have combined, the single survivor is A exactly when the original number of A particles was odd. Two such survivors can meet and compute the parity of the combined input. This requires no label detector or replacement step. The observation that XOR computes parity is familiar from [population protocols](https://www.cs.yale.edu/homes/aspnes/papers/power-of-population-protocols.pdf). This table consumes particles, so it also changes the population.

## Let the survivor meet a heavy

I preserves the heavy label in either order. A preserves it when the heavy acts first and exchanges B,C when the light acts first. With fair order the probabilities of changing direction are therefore zero and one half in the directed model. A second heavy initially moving in the same direction provides a way for the next meeting time to depend on that change. The state itself supplies the control bit. This is a candidate timed computation, with an important requirement that the lights combine before a heavy disrupts them.

## Why waiting for a settled weight loses the answer

With L lights and H heavies, the integer L+3H decreases by exactly one per reaction, including a heavy-heavy contact that preserves ordinary weight. A heavy can never disappear completely if any were present. With positive hop and contact rates on a finite ring and the [independent walks](RING_WALK.md), an available pair reaches contact and reacts almost surely if no earlier reaction occurs. Indeed its free gap walk is irreducible and has infinitely many opportunities. Repeating after each reaction shows that a nonempty input eventually leaves one particle.

The limiting weight is one for a light-only launch and two for a launch containing a heavy. Consequently any weight test using a later heavy encounter must read a transient or retain a history. The limit does not classify parity. These statements concern this particular contact table. They provide no generic shortcut for parity on a computer.
