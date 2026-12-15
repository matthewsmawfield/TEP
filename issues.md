# Open Issues

## Earth-MEO Holonomy: Action-Level Closure Still Required

The canonical `B0=+1` Step 88 result is reproducible as a conditional EFT benchmark, but it is not yet a prediction from one fully solved action-level Earth-Sun scalar configuration. The current calculation combines the two-branch Gauss-flux gradients, a local algebraic depth proxy for the envelope, a prescribed Galactic contribution to `xi_loc`, and the drift rate `H0`. The Step 88 artifact explicitly records the remaining need to derive the field, gradient, screening, and drift consistently from one action-level solution and to compute the experimental clock/reference model on the actual link geometry.

For the archived benchmark (`Lambda_dis = Lambda_T = 1.906804 meV`, `H_drift = 70 km/s/Mpc`, `k = 16.02994`, `B0 = +1`), independent evaluation of `direct_two_branch_triangle_holonomy` reproduces:

- `2,000 km / 60 deg` reference triangle: Gauss-flux gradient `H = -1.2715741e-20 s` per orientation; the CW-CCW difference has magnitude `2.5431482e-20 s`.
- `20,000 km` MEO with `1,000`, `2,000`, and `3,000 km` ground arcs: respectively `-5.6579277e-21`, `-2.2309244e-20`, and `-4.9017320e-20 s` per orientation.
- Differentiating the local algebraic depth proxy instead gives `+3.6599660e-20 s` on the reference triangle. That derivative has the opposite sign to the Gauss-law field gradient and is diagnostic only; it must not be reported as the physical-gradient result.
- The separate Step 15 R6 Hubble-normalized schematic connection gives `-4.3300561e-13 s`. It uses a different, conditional normalization and is not interchangeable with the Step 88 `B0=+1`, `Z(xi)^-1` result.

The existing Gauss-flux regression test passes and distinguishes the physical-gradient result from the proxy derivative. Close this issue only after an action-level field/profile solution, consistent lapse and environmental dressing, normalization map between R6 and R22, and link-level measurement/reference model have been implemented and independently checked. Do not use the proxy derivative or the R6 schematic amplitude as substitutes for that closure.

## step_90: two-zone secular drift closure (migration mechanism test) — RESOLVED, negative

**Question.** Can the interior saturation zone of an ambient-branch planet sustain a
differential secular lapse/mode drift |d ln omega_mode/dt| = 2 H0 (irremovable by
homogeneous time redefinition) that drives resonance-locked satellite migration at
da/dt/a = (4/3) H0, as proposed in TEP-UCD step_15?

**Answer: no.** New calculation `scripts/steps/step_90_two_zone_secular_drift_closure.py`
(`results/step_90_two_zone_secular_drift_closure.json`):

1. Mass-scale anatomy: the secular mass term is dominated by the nonlinear self-coupling
   3 lambda u^2 (density term negligible). Mass-length 15,480 R_E at the zero-floor
   leaking interior u ~ 3e-14 (the step_76/85 idealisation — no screening at all), but
   3.0 R_E at the canonical nested floor u_gal = 2.8e-7. The two-zone question cannot
   even be posed in the zero-floor pipeline.
2. Depth-resolved linear secular transmission T(r) on floor-shifted backgrounds:
   T(r) is FLAT in radius at every floor value (flatness < 1e-8 across the
   mode-relevant region). T_core = T_nearzone to within 4e-6 at the canonical floor —
   versus the order-unity differential the mechanism requires. The interior and the
   orbital zone respond as one unit.
3. Even the most generous misreading (uniform residual interpreted as a driver) gives
   t_mig ~ 6,100 Gyr at the canonical floor vs observed 10.06/10.81 Gyr — 600x too slow.
   The |d ln omega/dt| = 2H0 two-zone mechanism is not supported by the canonical
   transmission physics. The lunar/Titan migration-time coincidence is not explained
   by a TEP cosmic-drift resonance-locking channel.

**Pipeline bugs documented (transmission machinery):**
- nonlinear secant solves stall ("Radial Newton line search stalled") at any realistic
  nonzero ambient floor;
- the zero-floor nonlinear secant is non-convergent in r_out (T = 0.95 / 0.002 / 1.0 at
  r_out = 1e6 / 1e8 / 1e10 R_E) and contaminated by nonlinear self-stiffening at
  delta = 2.5e-11 — step_76's reported secant digits should be treated as unreliable
  until rerun with convergence control;
- the linear tangent on shifted backgrounds (step_90) is the reliable instrument.

**Open consistency flag (not resolved here):** the uniform pinning residual at the
canonical floor u_gal = 2.8e-7 implies a drift 2(1-T)H0 ~ 2.5e-13/yr (g00 convention)
exceeding the Hofmann-Mueller LLR bound, while step_87's LLR-passing closure uses the
zero-floor tangent. The nested-environment floor and the pinning closure need a joint
re-examination.
