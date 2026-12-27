# 24 · Does the threshold survive an uneven current?

**The radial prediction worked closely in three dimensions. A small uneven current shifted the transition.** The direction of the shift agreed on all four grids. We kept the radial part fixed when adding the uneven part. That also increased the energy of the push. [28](../28-shaping/) separates those effects with equal-energy comparisons.

We took the compact shape of [23](../23-cube/) with excess charge δ above the minimum on each grid. The predicted critical phase magnitude for a radial push is k★ = C δ^(3/4). The table gives the first excursion for both signs of k. Positive k initially moves charge inward. A strong inward push can cause expansion on the rebound, as in [22](../22-impulse/).

| Excess δ | Pattern | At 95% of k★ | At 99% | At 101% and 105% |
| ---: | --- | --- | --- | --- |
| 1/4 | Radial | Both return | Outward expands, inward returns | Both expand |
| 1/4 | Uneven | Both expand | Both expand | Both expand |
| 1/16 and 1/64 | Radial | Both return | Both return | Both expand |
| 1/16 and 1/64 | Uneven | Both return | Both expand | Both expand |

Each cell held on each grid. The two ways to classify a release, central amplitude and charge inside radius 12, agreed throughout. In 12 additional controls with no imposed flow, the central amplitude changed by less than 10⁻¹⁰ over the test. The precision of the stationary solve matters here.

## What we changed

Apply phase k f for the radial launch, or k(f + a g) for the uneven one. With r² = x² + y² + z²,

```text
f = r²/(100 + r²)
g = (x² − z² + xy − 2yz + 0.8zx + 2xyz/√(100 + r²))/(100 + r²).
```

The phase projection in 22 uses a sum against a weight invariant under axis permutations and reflections. Each part of g cancels in that sum. To first order the two launches give the same velocity to the slow expansion mode. Other modes can affect the outcome at finite amplitude.

Choose a so that f and ag cost the same gradient energy to quadratic order. For any pattern p that cost is proportional to the sum of Vᵢ Vⱼ (pᵢ − pⱼ)² over neighboring sites. The cross term vanishes by symmetry. The uneven kick therefore adds about twice as much energy as the radial kick, relative to the same stationary state.

Evolve the real component of u and both components of v at every interior site. The unused imaginary component of u stays zero from its initial conditions. We impose no spatial symmetry during the evolution. Use the fixed vacuum walls and centered time step of 23. Conjugating the spatial phase preserves the launch energy and total adjacent-layer charge. We set v_t = iΩv at launch. The largest observed absolute charge error was below 5 × 10⁻¹¹.

## What counts as expansion?

As in 22, subtract the observed central amplitude from its value at the minimum, then divide by the predicted half gap between the two shapes. Apply the same procedure to charge inside radius 12. The normalized readings start near −1. After each reading reaches −0.35, mark a return below −0.75 or an expansion past +2, whichever comes first. These criteria measure departure from the compact shape. They cannot tell whether a cloud later disperses.

`odd` is the norm of the part of the power |v|² that changes sign under spatial inversion, divided by the norm of the whole power. For every uneven launch its peak exceeded 0.00025. It stayed below 10⁻¹⁰ for radial launches. The |v|⁴ centroid moved less than 0.005. This tests a specific weak asymmetry. Fixed walls can also return radiation.

Run `python run.py 24` for [204 launches](trials.csv) and the [trajectories](tracks.csv). Exit values −1 and +1 mean return and expansion. Zero means neither threshold was crossed during the run. The trajectories include every fifth sample and all first crossings. `python verify.py` reconstructs both classifications and checks energies, charges and the 3D controls.
