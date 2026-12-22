//! Linear (1,1) standing mode in a reflecting unit square. This independent
//! recurrence checks numerical damping and dispersion, including the walls.
use std::f64::consts::{PI, SQRT_2};
use tablewave::{Grid, Solver, State, CFL, G};

const H: f64 = 0.04;
const A: f64 = H * 1e-6;

// The two projected coefficients have the same energy normalization.
// Integrate the nonlinear perturbation energy separately, without subtracting
// two almost-equal lake energies.
fn project(s: &Solver) -> (f64, f64, f64) {
    let grid = s.grid();
    let d = grid.dx();
    let c = (G * H).sqrt();
    let (mut a, mut b, mut energy) = (0., 0., 0.);
    for (k, q) in s.cells().iter().enumerate() {
        let (sx, cx) = (PI * ((k % grid.nx()) as f64 + 0.5) * d).sin_cos();
        let (sy, cy) = (PI * ((k / grid.nx()) as f64 + 0.5) * d).sin_cos();
        a += (q.h - H) * cx * cy;
        b += q.hu * sx * cy + q.hv * cx * sy;
        energy += G * (q.h - H).powi(2) + (q.hu * q.hu + q.hv * q.hv) / q.h;
    }
    (
        4. * d * d * a / A,
        2. * SQRT_2 * d * d * b / (A * c),
        4. * d * d * energy / (G * A * A),
    )
}

#[test]
fn oblique_mode_has_the_expected_phase_and_numerical_damping() {
    let c = (G * H).sqrt();
    let period = SQRT_2 / c;
    for n in [32, 64] {
        let grid = Grid::new(n, n, 1., 1.).unwrap();
        let mut s = Solver::new(grid, |x, y| {
            State::still(H + A * (PI * x).cos() * (PI * y).cos())
        })
        .unwrap();
        let initial = s.diagnostics();
        let d = grid.dx();
        // Even cosines and odd normal sines extend exactly to reflected ghosts.
        let decay = 4. * c / d * (0.5 * PI * d).sin().powi(2);
        let omega = SQRT_2 * c / d * (PI * d).sin();
        let (mut re, mut im) = (1., 0.);
        for cycles in [0.25, 1., 4.] {
            let target = cycles * period;
            while s.time() < target {
                let dt = s.step(target - s.time()).unwrap();
                let (r, i) = (1. - dt * decay, dt * omega);
                (re, im) = (r * re - i * im, i * re + r * im);
            }
            let (a, b, energy) = project(&s);
            let error = (a - re).hypot(b - im);
            let retained = s.diagnostics().available / initial.available;
            assert!((energy - retained).abs() < 2e-8);
            eprintln!("standing n={n} cycles={cycles} a={a} b={b} E/E0={energy} error={error}");
            // The solver is nonlinear, so this is a small-amplitude comparison.
            assert!(error < 2e-6);
            assert!((energy - (a * a + b * b)).abs() < 2e-6);
            assert!((energy - (re * re + im * im)).abs() < 4e-6);
        }
        // At four periods, log amplitude = -4√2 (1-CFL/2) π² d + O(d²).
        let slope = -re.hypot(im).ln() / d;
        let leading = 4. * SQRT_2 * (1. - CFL / 2.) * PI * PI;
        assert!((slope - leading).abs() < 0.2, "n={n} slope={slope}");
        assert!(re > 0. && im > 0.);
    }
}
