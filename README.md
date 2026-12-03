# How much CO₂ leakage could intermittent measurements miss?

**A conditional monitoring bound and sampling rule, illustrated with synthetic data.** A nondetection is not a zero annual leak rate. Here an instrument is assumed to bound the instantaneous, storage-derived CO₂ mass flow across a specified monitored boundary. With a separately justified bound on how fast that flow can change, we can compute exactly how much total leakage is compatible with its readings.

## Model and sharpness

Let q(t) be nonnegative leakage in kg/h for t in [0,T] hours. Assume q(t)≤C if a physical rate cap is available, and |q(t)−q(s)|≤K|t−s| for a site-justified change bound K in kg/h². Each point observation supplies a simultaneous deterministic interval l_i≤q(t_i)≤u_i, including readings at 0 and T. A nondetection could imply [0,u_i] only after a validated conversion from the monitored signal to whole-boundary mass flow. Raw concentration, uncertain background, and incomplete spatial coverage don't provide that interval by themselves.

Define the upper and lower functions:

    U(t) = min(C, min_i [u_i + K |t−t_i|])
    L(t) = max(0, max_i [l_i − K |t−t_i|]).

Omit C when unspecified. Every admissible q is bounded by L and U. If U(t_i)<l_i anywhere there is no compatible rate; otherwise U itself is compatible because it is K-Lipschitz, respects the rate cap and all sample intervals, and is nonnegative. Then each L(t)≤U(t) by applying the Lipschitz inequalities to U at the sample points. L is also compatible, by the same cone argument. Integrals of these envelopes are therefore the **sharp lower and upper bounds** on leaked mass under the stated assumptions. Convex combinations of L and U realize every intermediate mass. These are not statistical confidence intervals.

Ordered sample values of the upper envelope are obtained in two linear sweeps, propagating u_i forward and backward with increases of K times the time steps. An analogous procedure on negative lower readings gives the lower envelope. Between adjacent timestamps all left cones have slope +K and all right cones have slope −K, so only the minimum of two lines (and the optional rate cap) needs integration. The implementation does that with exact rational arithmetic. A capped or uncapped envelope is integrated over the actual observation window only; no extrapolation is implied.

## Why sample spacing matters

Suppose all nondetections have the same upper limit u and the cap is inactive (or absent). For adjacent samples separated by h_i, integration gives u*h_i + K*h_i²/4. Thus the maximum compatible mass is

    u*T + (K/4) Σ h_i².

For a fixed number m of intervals, equal spacing minimizes this bound, by the sum-of-squares inequality. The best possible bound for that fixed limit and cadence is u*T+K*T²/(4m). This gives a minimum sample count for a prescribed mass target in this setting. If the target is no larger than u*T and K>0, no finite cadence can certify it under these assumptions; improve detection, not just frequency. The formula needs modification if limits vary, the cap is active, or point-sample intervals don't cover actual sensor response times.

Example (synthetic): over 24 hours with u=0.1 kg/h and K=0.4 kg/h², five evenly spaced readings bound missed mass at **16.8 kg**. The same five readings at hours [0,1,2,3,24] only bound it at **46.8 kg**. Nine evenly spaced readings improve the bound to **9.6 kg**. For a 10 kg budget the formula requires at least eight intervals (nine sample times), assuming equal spacing and the same limit. The lower bound is zero in all three cases. The modeled K and u are demonstration values, not field recommendations.

No defensible K? With only finitely many point observations and a finite physical cap C, even continuity allows the rate to approach C almost everywhere while matching the samples in arbitrarily narrow neighborhoods. The supremum is then C*T for consistent observations. With neither constraint, the mass supremum is unbounded. An averaging instrument instead constrains integrals over its exposure windows; don't treat those as point assays.

## Field decision

Use spatial coverage or a defensible bound on unmonitored outlets, source attribution, and uncertainty intervals as inputs. Validate K or C independently over plausible failure scenarios; do not estimate the worst-case slope just by differencing the same sparse observations. A mass bound below a predeclared budget supports only the monitored boundary, time horizon, and assumptions. If those assumptions can't be justified, report nondetection **without** a cumulative upper bound derived from it. This is not a well-integrity assessment, emergency response procedure, or a claim that any actual project is leaking.

## Reproduce

Python 3.10+; standard library only.

    python bounds.py
    python -m unittest -v

Six tests cover the three schedules, caps, incompatible measurements, constant rates, and 200 seeded comparisons with a direct all-cones reference that integrates across every possible line crossing.

## Primary context

[Surface CO₂ leakage during two shallow subsurface CO₂ releases](https://doi.org/10.1029/2007GL032047) reports field experiments and discusses detection limits; it does not supply the synthetic assumptions used here. This note applies elementary Lipschitz envelopes and an exact sampling rule, not a new leakage-physics model or a claim of mathematical priority.
