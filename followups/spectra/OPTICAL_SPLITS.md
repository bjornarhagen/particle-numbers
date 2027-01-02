# Which hidden copies still fit the readings?

Experimental · [Infrared comparison](OPTICAL_INFRARED.md) · [Observations and credit](OPTICAL_PREDICTION.md) · [Verifier](optical_splits.py) · [Control](optical_splits_check.py)

Ruling out one hidden rule leaves many others. Keep the same selected wavelengths. For the [crossed transitions](OPTICAL_CLOSURE.md), vary the signed splitting δ as a fraction of the red wavenumber. Negative values switch which branch moves up.

| Allowed change in each wavelength | Vega, allowed δ in percent | Sirius, allowed δ in percent |
|---:|---:|---:|
| 0.05% | −0.09785 to +0.13617 | −0.13956 to +0.09446 |
| 0.10% | −0.21487 to +0.25317 | −0.25657 to +0.21146 |
| 0.25% | −0.56594 to +0.60415 | −0.60764 to +0.56244 |

The same δ can fit both stars at the 0.25% allowance from approximately **−0.566% to +0.562%**, including zero. These are feasibility intervals conditional on the assignments and independent wavelength bounds. They carry no statistical coverage guarantee.

## How to compute the interval

Use D, R and k from the derivation. For a fixed allowance η, every lower endpoint must fall below or at every upper endpoint. When |δ| < 1, multiplying by the positive denominators gives

    (Dᵢ−ηRᵢ) kⱼ ≤ (Dⱼ+ηRⱼ) kᵢ.

Each of these six nontrivial inequalities is linear in δ. Intersect their half-lines. The program works on the binary readings as exact rational numbers. The control substitutes both endpoints back into the minimum-tolerance formula and checks points just outside.

## What the test can never see

If both series always preserve the copy, every transition cancels its common copy offset. Even perfect wavelength data of this form then put no bound on that common offset. Measuring a different transition helps only if the two proposed rules disagree on it.

Run the verifier with `--fits` using either of the linked inputs. Its default and the control use artificial examples.
