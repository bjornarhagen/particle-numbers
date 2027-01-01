# Send the hidden seven through a finite-speed line

Experimental · [String](STRING_RETURN.md) · [Nonlinear copy](TILT_DRIVER.md) · [Two readings](local_reading.py) · [Fault tests](local_faults.py)

**The product cloud for 0 × 7 can send zero and seven separately through the same initially vibrating string.** A later shear produces fourteen from the seven. Every communication restores the string and has zero net work at both controls. This separates finite propagation through a medium from the [moving contact](RETURN_ENERGY.md) model.

## Connect a prepared product at one port

Use the [three-position stock](ONE_STOCK.md) with independent heights ±1. For each of its six weighted elements put the observable A=m v on the first port when sending the ordinary number. To send the second input instead, use A=m v f(u) with f(u)=(1−cos(2πu))/u and f(0)=0. The source has canonical area weighted by m. The source is already a prepared product. The coupler supplies the position and frequency calibration.

Use a unit target at the other port with horizontal coordinate zero, B equal to minus that coordinate and initial vertical coordinate zero. During a [string contact](STRING_RETURN.md) both A and B are conserved. The source moves by the flow of its own observable for total parameter B=0, so it returns. The target gains A. The transient nonlinear flow exists by the [bounded derivative estimate](TILT_DRIVER.md). Summing the six gains in the target thus exports one reading. Repeat with a fresh target for the other reading.

To drive a later shear, exchange the port roles, reflecting the string description for this last gate. Use the second output's vertical value as its source observable and −u²/2 on a unit target at (2,0). The code retains the same wave arrays and computes the gate at fixed names for the two roles. Reflecting the initial vibration makes no change to the resulting gate, since every free vibration cancels. The receiving target gains twice the hidden reading and the driver recoils by −2.

## Cost and controls

This test uses 13 slots of 108 time units, or 1,404 in all. It assumes stationary local register banks and changing local connections between slots. No time or energy for the selection hardware is modeled. The calculation uses exact half-integer horizontal positions where the cosine is ±1. The analytic formula works at any real translation with the calibrated motion. An inverse shear would be needed to restore the last driver.

At 1 × 0 a [change of first speed](ONE_STOCK.md) produces outputs 0 and −2/5, then −4/5 at the later gate. Every string and work check passes. A one-percent source imbalance turns a separate balanced zero into 1/200. An echo delay spoils line recovery itself. These failures show why the information sent, the response of the next register and the state of the medium must be measured separately.
