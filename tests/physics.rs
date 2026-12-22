use tablewave::{Grid, Scene, Solver, State, CFL, G};

#[test]
fn two_columns_balance_mass_and_pressure() {
    let g = Grid::new(2, 1, 1., 0.5).unwrap();
    let (a, b) = (0.08, 0.02);
    let mut s = Solver::new(g, |x, _| State::still(if x < 0.5 { a } else { b })).unwrap();
    let speed = (G * a).sqrt();
    let dt = s.step(1.).unwrap();
    assert!((dt - CFL / (speed / g.dx() + speed / g.dy())).abs() < 1e-15);
    let transfer = 0.5 * dt / g.dx() * speed * (a - b);
    let impulse = 0.25 * dt / g.dx() * G * (a * a - b * b);
    assert!((s.cells()[0].h - (a - transfer)).abs() < 1e-15);
    assert!((s.cells()[1].h - (b + transfer)).abs() < 1e-15);
    for q in s.cells() {
        assert!((q.hu - impulse).abs() < 1e-15);
        assert_eq!(q.hv, 0.);
    }
}

#[test]
fn still_and_empty_trays_are_fixed_points() {
    for (nx, ny) in [(1, 1), (1, 9), (6, 1), (23, 11)] {
        for h in [0., 0.04] {
            let grid = Grid::new(nx, ny, 1., 0.5).unwrap();
            let mut s = Solver::new(grid, |_, _| State::still(h)).unwrap();
            s.advance_to(0.501).unwrap();
            assert_eq!(s.time(), 0.501);
            assert!(s.cells().iter().all(|q| *q == State::still(h)));
            if h == 0. {
                assert_eq!(s.steps(), 1);
            }
        }
    }
}

#[test]
fn conservation_and_positivity_through_wall_reflections() {
    for case in [Scene::Ripple, Scene::Dam, Scene::Dry] {
        let mut s = case.solver(58, 35).unwrap();
        let initial = s.diagnostics();
        for i in 1..=40 {
            s.advance_to(i as f64 * 0.04).unwrap();
            let d = s.diagnostics();
            assert!(d.min_depth >= 0. && d.max_depth.is_finite() && d.max_speed.is_finite());
            assert!(
                (d.volume / initial.volume - 1.).abs() < 5e-14,
                "{case} at t={} -> {d:?}",
                s.time()
            );
            assert!(d.energy <= initial.energy * (1. + 1e-12));
        }
        assert!(s.diagnostics().energy < initial.energy);
    }
}

#[test]
fn moving_water_and_exact_dry_patches_on_anisotropic_mesh() {
    // Reproducible mixture of wet and empty cells, including nonzero wall velocities.
    let mut bits = 20261219_u64;
    let mut unit = || {
        bits = bits.wrapping_mul(6364136223846793005).wrapping_add(1);
        (bits >> 11) as f64 / (1_u64 << 53) as f64
    };
    let grid = Grid::new(33, 17, 0.8, 0.2).unwrap();
    let mut s = Solver::new(grid, |_, _| {
        let h = if unit() < 0.25 { 0. } else { 0.08 * unit() };
        State::moving(h, unit() - 0.5, unit() - 0.5)
    })
    .unwrap();
    let v0 = s.diagnostics().volume;
    for _ in 0..120 {
        let dt = s.dt_limit().unwrap();
        assert_eq!(s.step(1.).unwrap(), dt);
        let d = s.diagnostics();
        assert!(d.min_depth >= 0. && (d.volume / v0 - 1.).abs() < 5e-14);
    }
}

#[test]
fn invalid_input_and_failed_steps_do_not_commit() {
    assert!(Grid::new(0, 16, 1., 1.).is_err());
    assert!(Grid::new(usize::MAX, 16, 1., 1.).is_err());
    assert!(Grid::new(1, 1, f64::NAN, 1.).is_err());
    let g = Grid::new(1, 1, 1., 1.).unwrap();
    for q in [
        State::still(-0.1),
        State::still(f64::NAN),
        State {
            h: 0.,
            hu: 0.2,
            hv: 0.,
        },
    ] {
        assert!(Solver::new(g, |_, _| q).is_err());
    }
    let mut s = Solver::new(g, |_, _| State::still(1e200)).unwrap();
    let before = s.cells().to_vec();
    assert!(s.step(1.).is_err());
    assert_eq!(s.cells(), before);
    assert_eq!(s.steps(), 0);
    assert_eq!(s.time(), 0.);
    assert!(s.advance_to(-1.).is_err());
    assert!(s.advance_to(f64::NAN).is_err());
    assert!(s.step(0.).is_err());
}

#[test]
fn exact_swirling_steady_state_refines_in_both_dimensions() {
    // Radial pressure gradient balances centripetal acceleration:
    // g dh/dr = omega² r z^4. The vortex has compact support away from walls.
    let errors = [32, 64, 128].map(|n| {
        let grid = Grid::new(n, n, 1., 1.).unwrap();
        let (r, omega, h0) = (0.16, 4., 0.03);
        let mut s = Solver::new(grid, |x, y| {
            let (x, y) = (x - 0.5, y - 0.5);
            let z = (1. - (x * x + y * y) / (r * r)).max(0.);
            let h = h0 - omega * omega * r * r * z.powi(5) / (10. * G);
            State::moving(h, -omega * y * z * z, omega * x * z * z)
        })
        .unwrap();
        let initial = s.cells().to_vec();
        s.advance_to(0.08).unwrap();
        let (mut eh, mut eq, mut dh, mut dq) = (0., 0., 0., 0.);
        for (q, p) in s.cells().iter().zip(initial) {
            eh += (q.h - p.h).abs();
            eq += (q.hu - p.hu).hypot(q.hv - p.hv);
            dh += (h0 - p.h).abs();
            dq += p.hu.hypot(p.hv);
        }
        eprintln!(
            "vortex n={n} relative L1(anomaly, flux) = {}, {}",
            eh / dh,
            eq / dq
        );
        (eh / dh, eq / dq)
    });
    for pair in errors.windows(2) {
        assert!(pair[1].0 < pair[0].0 && pair[1].1 < pair[0].1);
    }
    assert!(errors[2].0 < 0.20 && errors[2].1 < 0.20);
}

#[test]
fn exact_initial_volume_including_cut_columns() {
    for nx in [1, 2, 3, 4, 49, 50, 99] {
        for (case, volume) in [(Scene::Dam, 0.05), (Scene::Dry, 0.04)] {
            let s = case.solver(nx, 5).unwrap();
            assert!((s.diagnostics().volume - volume).abs() < 1e-16);
            if nx % 2 == 1 {
                assert_eq!(s.cells()[nx / 2].h, volume);
            }
        }
    }
}

#[test]
fn global_directional_speeds_and_output_caps() {
    let grid = Grid::new(4, 2, 0.8, 0.2).unwrap();
    // Different cells determine each directional maximum.
    let mut s = Solver::new(grid, |x, _| {
        if x < 0.4 {
            State::moving(0.02, -1.5, 0.)
        } else {
            State::moving(0.04, 0., -1.)
        }
    })
    .unwrap();
    let ax = 1.5 + (G * 0.02).sqrt();
    let ay = 1. + (G * 0.04).sqrt();
    let expected = 0.8 / (ax / 0.2 + ay / 0.1);
    assert!((s.dt_limit().unwrap() - expected).abs() < 1e-15);
    let cap = 0.25 * expected;
    assert_eq!(s.step(cap).unwrap(), cap);
    let before = s.cells().to_vec();
    s.advance_to(cap).unwrap();
    assert!(s.advance_to(cap / 2.).is_err());
    assert_eq!(s.cells(), before);
    assert_eq!(s.steps(), 1);
}
