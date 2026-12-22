# Finite volumes in a closed tray

## State and update

Each cell stores the average `U = (h, m, n) = (h, hu, hv)` in double precision. Length and depth are in metres, time is in seconds and gravity is `g = 9.81 m/s²`. A dry cell has `h = m = n = 0` and zero velocity. Otherwise `u = m/h` and `v = n/h`. The inviscid flat-bed equations have the following fluxes.

```text
∂t U + ∂x F + ∂y G = 0                    p = g h² / 2
F = (m, m u + p, n u)                     G = (n, m v, n v + p)
```

Use piecewise constant states, the Rusanov (local Lax–Friedrichs) flux and unsplit forward Euler. Orient each face in the positive coordinate direction. For a vertical face between states L and R, let `c = √(g h)`.

```text
a = max(|u_L| + c_L, |u_R| + c_R)
F* = (F(L) + F(R) − a (R − L)) / 2
U' = U − (dt/dx)(F*_east − F*_west) − (dt/dy)(G*_north − G*_south)
```

Use v and the analogous G for horizontal faces. The reference reads one immutable state and writes the next state to a second plane. Both cells sharing a face evaluate the same ordered flux, with opposite signs in the update. At a wall mirror only the normal momentum. The wall mass and tangential momentum fluxes vanish. Normal pressure can exert a force. Summing the depth update leaves no boundary transport, so volume is conserved up to floating-point error.

## Time step and nonnegative depth

At each step take separate maxima over the entire old grid. Mirrored ghost states have the same speed bounds. For an output target cap the step at the remaining time. A completely dry tray can advance directly to the requested time. Fixed-work benchmarks use a one-second cap.

```text
Ax = max_cells (|u| + √(g h))             Ay = max_cells (|v| + √(g h))
dt = min(cap, 0.80 / (Ax/dx + Ay/dy))
```

Expanding the mass update gives the following coefficient on the central depth.

```text
1 − dt/2 · ((aW+aE)/dx + (aS+aN)/dy) ≥ 1 − 0.80 = 0.20
```

The west and east coefficients are `dt/(2 dx)` times `(aW + uW)` and `(aE − uE)`. The south and north coefficients have the same form with v. All are nonnegative. This proves positivity in exact arithmetic with initially nonnegative water, including an empty half-tray. At each step both engines reject any nonfinite conserved field, negative depth or momentum in an empty cell. A failed candidate leaves the preceding accepted state in place. There is no depth floor, renormalization or clipping.

`last_courant` is the actual directional sum `dt (Ax/dx + Ay/dy)`, evaluated as `0.80 (dt / dt_limit)`. At initialization it is zero. Shortened steps can be far below 0.80. Using one unsplit bound also matters for a planar wave with zero y velocity, since `Ay` still contains its gravity-wave speed.

## Parallel equivalence

The optimized engine caches two rows of primitive values, the x faces and one row of y faces per worker. Adjacent cells reuse their common face. A horizontal boundary between worker bands is evaluated twice, in identical argument order. Old rows are read-only during a step. Each worker has exclusive access to one output band and can read one neighbouring row at either side of its input band. The calling thread also computes a band.

Workers report their maximum directional speeds to the caller. The caller decides when a full candidate is accepted and broadcasts the next step. The only numerical reduction needed to select a step is a pair of maxima. The worker team serves an entire benchmark trial or all output intervals of one demo. Frame callbacks see committed states only. Only safe standard-library Rust is used.

## Measurements

Let `dA = dx dy` and `H̄` denote the grid mean depth. The solver accumulates diagnostics in a fixed cell order using compensated sums. All momenta and energies below are divided by constant density.

```text
V = dA Σ h                                        [m³]
P = dA Σ (hu, hv)                                  [m⁴/s]
K = dA Σ h (u² + v²) / 2                           [m⁵/s²]
E = K + (g/2) dA Σ h²
E_available = K + (g/2) dA Σ (h − H̄)²
```

The last line measures energy above a flat, still surface holding the same volume. Computing it directly avoids subtracting large background energies when the waves are tiny. A shock can dissipate energy in the ideal equations. The first-order discretization also damps smooth waves. Relative volume drift is `(V − V₀)/V₀`. Reported maxima over frames only cover those saved times.

## Gate solutions before wall contact

Set `x₀ = 0.5 m`, `hL = 0.08 m`, `cL = √(g hL)` and `ξ = (x − x₀)/t`. Inside the expanding fan the depths and velocities are

```text
h = (2 cL − ξ)² / (9g)                            u = 2 (cL + ξ) / 3
```

- **Wet right side.** For `hR = 0.02 m` solve for the intermediate depth `h*` between hR and hL by bisection. Match the rarefaction velocity `2(cL − √(g h*))` to the shock velocity relation `(h* − hR)√[g(1/h* + 1/hR)/2]`. The fan runs from `−cL` to `u* − √(g h*)`. The star state is constant from the tail to the shock, which moves at `h* u* / (h* − hR)`. Resting states lie outside the two waves.
- **Dry right side.** Ritter’s expansion spans `−cL ≤ ξ ≤ 2cL` and joins the resting left depth to vacuum. The edge moves at `2cL`. For a positive threshold `hₜ < hL`, the exact contour is `x₀ + t (2cL − 3√(g hₜ))`. The measured contour in the dry-edge sweep is the right face of the last cell with average depth strictly greater than the threshold. It has grid-scale location uncertainty. Tiny traces from numerical diffusion make the threshold of exactly zero especially misleading.

The [profile generator](../src/exact.rs) splits cells at each wave boundary. Two-point Gauss–Legendre integration is exact for the quadratic h and cubic hu in the fan, up to rounding. The tests separately use [Simpson integration for wet waves](../tests/wet_break.rs) and [polynomial antiderivatives for dry waves](../tests/dry_break.rs). They check the analytic mass and momentum integrals as well. Profiles stop after the earlier of the fan head touching the left wall and the front touching the right wall, approximately 0.564 s for wet and 0.282 s for dry.

Errors compare cell averages. Relative L¹ is `Σ |numerical − exact| / Σ |exact|` for each component on equal-area cells. The largest single-cell depth error can grow while the integrated error decreases, since a small shock displacement can still move a jump into a different cell. The observed order for successive doublings is `log₂(error_coarse / error_fine)`.

## Independent two-dimensional checks

### Reflected momentum

The outward numerical normal stress at a wall is `p + h uₙ² + (|uₙ| + c) h uₙ`, where `uₙ` points out of the tray. Multiply by the wall segment length, inward normal and time step, then sum over the four boundaries. [The impulse test](../tests/balances.rs) compares this independently accumulated change with integrated momentum over 300 steps, including reflected waves and dry cells.

### Steady vortex

Write centred coordinates as X,Y, radius r and `z = max(1 − r²/R², 0)`. Use `(u,v) = Ω z² (−Y,X)` and `h = H − Ω² R² z⁵/(10g)` with `H = 0.03 m`, `Ω = 4/s` and `R = 0.16 m`. Radial pressure acceleration `g dh/dr = Ω² r z⁴` balances the centripetal acceleration. Flow is stationary and vanishes near all walls. [The test](../tests/physics.rs) compares to the initial samples at 0.08 s and normalizes by the depth anomaly and vector momentum magnitude.

### Spread of a compact ripple

Take `h = H + A max(1 − r²/R², 0)⁴` initially at rest. Define `M = ∫(h − H) dA` and the signed second moment `I = ∫r² (h − H) dA`. A trough contributes negatively. Until a wall or shock intervenes, the disturbance has compact support and its excess energy is constant. Integrating mass and momentum by parts gives

```text
I′ = 2 ∫ (X hu + Y hv) dA
I″ = 2 ∫ [h (u² + v²) + g (h² − H²)] dA = 4 E_excess
I(t)/M = R²/6 + (2 g H + 5 g A/9) t²
```

Here `E_excess` is the energy above the original uniform depth H, distinct from the available energy above the mean. The initial integrals give `M = π R² A/5` and `∫(h − H)² dA = π R² A²/9`. [The test](../tests/balances.rs) uses H = 30 mm, A = 1.5 mm and R = 120 mm at 0.12 s. It integrates r² inside each piecewise-constant cell by adding `(dx² + dy²)/12` to the squared centre radius.

### Standing waves and damping

[The rectangular test](../tests/standing_wave.rs) projects the linearized equations onto one oblique mode with distinct x and y wavenumbers. It checks both discharges and depth against a three-coefficient discrete recurrence and checks convergence toward the continuum mode.

[The longer square-tray study](../examples/standing.rs) uses `H = 0.04 m`, `A/H = 10⁻⁶` and `c = √(gH)`. Start with the following mode at `a = 1, b = 0`.

```text
h − H = A a cos(πx) cos(πy)
hu = A c b sin(πx) cos(πy) / √2
hv = A c b cos(πx) sin(πy) / √2
```

The continuum linear solution has `a + i b = exp(i √2 π c t)`, with period `T = √2 / c`. The solver advances the full nonlinear equations. At each sampled time take discrete inner products against the three spatial basis functions to recover a and b. For the independently linearized first-order scheme on square cells of width d, the complex coefficient is multiplied at each actual time step by

```text
1 − dt (4c/d) sin²(π d/2) + i dt (√2 c/d) sin(π d).
```

The real damping term follows from the second differences in the Rusanov flux and the imaginary term from centred first differences. The recurrence uses the solver’s accepted step lengths and no numerical fields. Its discrepancy from the nonlinear projection includes small nonlinear and rounding effects. The phase error is the signed difference from the continuum angle, wrapped into ±180°. The fraction of available energy should be close to `a² + b²` at this amplitude. The smooth standing wave separates grid damping from the physical energy loss at a shock.

These are tests of the discretization against ideal equations. No laboratory measurements or site-specific validation enter any comparison.
