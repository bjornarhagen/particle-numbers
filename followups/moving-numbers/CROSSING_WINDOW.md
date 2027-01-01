# How wide may the ordinary receiver be?

Experimental · [Bound](crossing_window.py) · [Positions](crossing_check.py) · [Carrier](SIMPLE_ZERO.md)

Keep the [single-sensor experiment](SIMPLE_ZERO.md) and its exact launches and time. Allow the receiver to report any nonnegative weighted average of total weight one supported within 1/(50N) of s=1/2. This includes a shifted point, a uniform window, and different asymmetric windows on each run. **The ordinary integer still rounds correctly with absolute measurement error up to 2 × 10⁻⁷/N⁴.** At capacity one the entire allowed interval is four percent of the pulse width.

Write u=s−1/2 and h=1/(50N). Since |f|≤1, |F|≤|u| here. Also 1−f=36u²−240u⁴+448u⁶ lies between zero and 36u². The leading term can therefore change the reading by at most 36N²h².

In the [mixed formula](RELATIVE_SERIES.md) use |Dₖ|≤3ᵏ/k! from the support and unit bounds. Put x=9h²/64 since λ=1/64. After dividing by λ, terms beyond the ordinary one cost at most (1+h/3)x/(1−x) by dropping factorials and summing the geometric majorant. To compare with the integers multiply by 225N²/4. Together the two costs are below 45N²h²=0.018.

The independent bound on all terms nonlinear in at least one sender was uniform over the whole rectangle. It still costs at most 0.163125. The raw measurement cost is 0.288. Each bound holds pointwise and hence for any of the stated averages. The sum stays below 0.47. This controls the finite integer experiment. Away from the exact crossing higher moments can leak back into the unrounded real value.

This result permits an unknown spatial weighting with restricted support. It assumes exact gain, timing and carrier shape. It does not cover a detector that pushes back on the string. The next useful control is to change the delivered carrier itself while requiring a single fixed reader.
