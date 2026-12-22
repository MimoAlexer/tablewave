//! Independent balances for a closed tray and a short-time 2D ripple.
use std::f64::consts::PI;
use tablewave::{BreakSolution, Grid, Scene, Solver, State, CFL, G};

// qn is discharge along the OUTWARD normal. At a mirrored face the
// tangential flux vanishes, leaving pressure, advection and Rusanov viscosity.
fn wall_pressure(h: f64, qn: f64) -> f64 {
    if h == 0. {
        return 0.;
    }
    let un = qn / h;
    0.5 * G * h * h + qn * (un + un.abs() + (G * h).sqrt())
}

fn boundary_force(s: &Solver) -> (f64, f64) {
    let g = s.grid();
    let mut fx = 0.;
    let mut fy = 0.;
    for row in s.cells().chunks_exact(g.nx()) {
        let (w, e) = (row[0], row[g.nx() - 1]);
        fx += (wall_pressure(w.h, -w.hu) - wall_pressure(e.h, e.hu)) * g.dy();
    }
    for i in 0..g.nx() {
        let (b, t) = (s.cells()[i], s.cells()[i + (g.ny() - 1) * g.nx()]);
        fy += (wall_pressure(b.h, -b.hv) - wall_pressure(t.h, t.hv)) * g.dx();
    }
    (fx, fy)
}

#[test]
fn integrated_boundary_force_matches_momentum_after_reflections() {
    // Unequal spacings, an initially dry corner, and nonzero velocities
    // at the walls exercise both normal signs and the numerical pressure.
    let grid = Grid::new(37, 19, 1., 0.35).unwrap();
    let mut s = Solver::new(grid, |x, y| {
        if x + y > 0.98 {
            State::still(0.)
        } else {
            State::moving(0.05 - 0.025 * x + 0.01 * y, 0.13 - 0.2 * y, 0.1 * x - 0.08)
        }
    })
    .unwrap();
    let initial = s.diagnostics();
    let scale = initial.volume * (G * initial.max_depth).sqrt();
    let (mut px, mut py) = initial.momentum;
    let mut worst = 0.0_f64;
    for step in 0..300 {
        let (fx, fy) = boundary_force(&s);
        let cap = if step % 17 == 0 { 0.001 } else { 1. };
        let dt = s.step(cap).unwrap();
        assert!(s.last_courant() > 0. && s.last_courant() <= CFL + 1e-14);
        px += dt * fx;
        py += dt * fy;
        let (mx, my) = s.diagnostics().momentum;
        let error = (mx - px).hypot(my - py) / scale;
        assert!(error < 2e-13, "step {step}, scaled impulse error {error}");
        worst = worst.max(error);
    }
    eprintln!("300-step maximum scaled wall impulse error = {worst:e}");
}

#[test]
fn compact_ripple_approaches_analytic_second_moment() {
    // For a smooth pulse before wall contact, the signed excess-depth
    // moment I = integral r²(h-H) satisfies I'' = 4(E_relative + g H M).
    // Here M = pi R² A / 5 and E_relative = g pi R² A² / 18 initially.
    const H: f64 = 0.03;
    const A: f64 = 0.0015;
    const R: f64 = 0.12;
    const T: f64 = 0.12;
    let mass = PI * R * R * A / 5.;
    let expected = R * R / 6. + (2. * G * H + 5. * G * A / 9.) * T * T;
    let errors = [32, 64, 128].map(|n| {
        let grid = Grid::new(n, n, 1., 1.).unwrap();
        let r2 = |x: f64, y: f64| (x - 0.5).powi(2) + (y - 0.5).powi(2);
        let mut s = Solver::new(grid, |x, y| {
            State::still(H + A * (1. - r2(x, y) / (R * R)).max(0.).powi(4))
        })
        .unwrap();
        s.advance_to(T).unwrap();
        let mut moment = 0.;
        for (k, q) in s.cells().iter().enumerate() {
            let x = ((k % n) as f64 + 0.5) * grid.dx();
            let y = ((k / n) as f64 + 0.5) * grid.dy();
            moment += r2(x, y) * (q.h - H);
        }
        let measured = moment * grid.dx() * grid.dy() / mass;
        let error = (measured / expected - 1.).abs();
        eprintln!("ripple n={n} I/M={measured} exact={expected} relative error={error}");
        error
    });
    // First-order numerical diffusion broadens this smooth pulse.
    assert!(errors.windows(2).all(|p| p[1] < 0.65 * p[0]), "{errors:?}");
    assert!(errors[2] < 0.12, "{errors:?}");
}

#[test]
fn profile_availability_and_initial_cut_cell() {
    assert!(BreakSolution::for_scene(Scene::Ripple).is_none());
    for (case, middle) in [(Scene::Dam, 0.05), (Scene::Dry, 0.04)] {
        let solution = BreakSolution::for_scene(case).unwrap();
        let contact = solution.contact_time();
        assert!(contact.is_finite() && contact > 0.);
        assert!(solution.profile(7, contact).is_some());
        assert!(solution
            .profile(7, f64::from_bits(contact.to_bits() + 1))
            .is_none());
        for time in [-0.01, f64::NAN, f64::INFINITY, contact * 1.001] {
            assert!(solution.profile(7, time).is_none());
        }
        assert!(solution.profile(0, 0.).is_none());
        for nx in [1, 7, 8, 101] {
            let row = solution.profile(nx, 0.).unwrap();
            let s = case.solver(nx, 1).unwrap();
            assert_eq!(row.len(), nx);
            for (q, initial) in row.iter().zip(s.cells()) {
                assert!((q.h - initial.h).abs() < 1e-14);
                assert_eq!((q.hu, q.hv), (0., 0.));
            }
            if nx % 2 == 1 {
                assert!((row[nx / 2].h - middle).abs() < 1e-14);
            }
        }
    }
}

#[test]
fn available_energy_resolves_small_waves_and_matches_the_closed_tray_identity() {
    // Binary-exact offsets put the wave energy well below one ulp of the
    // lake energy. Subtracting the lake baseline from the total loses it.
    let grid = Grid::new(2, 1, 1., 0.5).unwrap();
    let a = 2.0_f64.powi(-40);
    let tiny = Solver::new(grid, |x, _| {
        State::still(0.0625 + if x < 0.5 { a } else { -a })
    })
    .unwrap()
    .diagnostics();
    let expected = 0.5 * G * a * a * 0.5;
    assert!((tiny.available / expected - 1.).abs() < 1e-13);
    assert_eq!(tiny.kinetic, 0.);

    // A non-unit area exposes a missing area factor in the resting energy.
    let grid = Grid::new(24, 11, 1., 0.375).unwrap();
    let mut s = Solver::new(grid, |x, y| {
        State::moving(if x < 0.5 { 0.08 } else { 0. }, 0.1 + y, -0.2 * x)
    })
    .unwrap();
    for _ in 0..40 {
        let d = s.diagnostics();
        let rest = 0.5 * G * d.volume * d.volume / 0.375;
        let kinetic = s
            .cells()
            .iter()
            .filter(|q| q.h > 0.)
            .map(|q| 0.5 * (q.hu * q.hu + q.hv * q.hv) / q.h)
            .sum::<f64>()
            * grid.dx()
            * grid.dy();
        assert!(d.kinetic >= 0. && d.available >= d.kinetic);
        assert!((d.kinetic - kinetic).abs() < 2e-13 * d.energy);
        assert!((d.available + rest - d.energy).abs() < 2e-13 * d.energy);
        s.step(1.).unwrap();
    }
}
