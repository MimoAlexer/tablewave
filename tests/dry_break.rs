//! Ritter's expansion onto an initially dry bed, before a wave reaches a wall.
use tablewave::{Grid, Solver, State, G};

const H: f64 = 0.08;
const T: f64 = 0.18;
const X0: f64 = 0.5;

fn exact_average(x0: f64, x1: f64) -> (f64, f64) {
    let c = (G * H).sqrt();
    let left = (x0 - X0) / T;
    let right = (x1 - X0) / T;
    let a = (-c).clamp(left, right);
    let b = (2. * c).clamp(left, right);
    // In the fan w=2c-xi, h=w²/(9g), u=2(c+xi)/3. Integrate in xi.
    let primitive = |xi: f64| {
        let w = 2. * c - xi;
        (
            -w.powi(3) / (27. * G),
            -2. * c * w.powi(3) / (27. * G) + w.powi(4) / (54. * G),
        )
    };
    let (ha, qa) = primitive(a);
    let (hb, qb) = primitive(b);
    (
        ((a - left) * H + hb - ha) / (right - left),
        (qb - qa) / (right - left),
    )
}

#[test]
fn dry_front_refines_in_depth_and_discharge() {
    assert!(2. * (G * H).sqrt() * T < 1. - X0);
    let errors = [128, 256, 512].map(|n| {
        let grid = Grid::new(n, 2, 1., 0.25).unwrap();
        let mut s = Solver::new(grid, |x, _| State::still(if x < X0 { H } else { 0. })).unwrap();
        s.advance_to(T).unwrap();
        let (mut eh, mut eq, mut mass, mut impulse) = (0., 0., 0., 0.);
        for (i, q) in s.cells()[..n].iter().enumerate() {
            let (h, hu) = exact_average(i as f64 * grid.dx(), (i + 1) as f64 * grid.dx());
            eh += (q.h - h).abs() * grid.dx();
            eq += (q.hu - hu).abs() * grid.dx();
            mass += h * grid.dx();
            impulse += hu * grid.dx();
            assert!(q.h >= 0.);
            assert_eq!(q.hv, 0.);
            assert_eq!(*q, s.cells()[n + i]);
        }
        assert!((mass - X0 * H).abs() < 1e-13);
        assert!((impulse - 0.5 * G * H * H * T).abs() < 1e-13);
        eprintln!(
            "dry nx={n} relative L1(h,hu) = {}, {}",
            eh / mass,
            eq / impulse
        );
        (eh / mass, eq / impulse)
    });
    for pair in errors.windows(2) {
        assert!(pair[1].0 < pair[0].0 && pair[1].1 < pair[0].1);
    }
    assert!(errors[2].0 < 0.015 && errors[2].1 < 0.07);
}

#[test]
fn exported_dry_profiles_match_independent_antiderivatives() {
    use tablewave::{BreakSolution, Scene};

    let exact = BreakSolution::for_scene(Scene::Dry).unwrap();
    for nx in [17, 128, 511] {
        let row = exact.profile(nx, T).unwrap();
        assert_eq!(row.len(), nx);
        let dx = 1. / nx as f64;
        for (i, cell) in row.iter().enumerate() {
            let (h, hu) = exact_average(i as f64 * dx, (i + 1) as f64 * dx);
            assert!((cell.h - h).abs() < 5e-13, "h at nx={nx}, i={i}");
            assert!((cell.hu - hu).abs() < 5e-13, "hu at nx={nx}, i={i}");
            assert_eq!(cell.hv, 0.);
            assert!(cell.h >= 0.);
            if i as f64 * dx >= X0 + 2. * (G * H).sqrt() * T {
                assert_eq!(*cell, State::still(0.));
            }
        }
    }
}

#[test]
fn one_row_with_square_cells_reproduces_the_full_tray() {
    use tablewave::Scene;

    // Keep dy = dx. A metre-wide single row changes the unsplit CFL step.
    let nx = 64;
    let grid = Grid::new(nx, 1, 1., 1. / nx as f64).unwrap();
    for (scene, right) in [(Scene::Dry, 0.), (Scene::Dam, 0.02)] {
        let mut strip =
            Solver::new(grid, |x, _| State::still(if x < X0 { H } else { right })).unwrap();
        let mut tray = scene.solver(nx, nx).unwrap();
        strip.advance_to(T).unwrap();
        tray.advance_to(T).unwrap();
        assert_eq!(strip.steps(), tray.steps());
        for row in tray.cells().chunks_exact(nx) {
            assert_eq!(strip.cells(), row);
        }
    }
}

#[test]
fn a_nonzero_tail_is_not_a_wetting_front() {
    let nx = 128;
    let grid = Grid::new(nx, 1, 1., 1. / nx as f64).unwrap();
    let mut s = Solver::new(grid, |x, _| State::still(if x < X0 { H } else { 0. })).unwrap();
    s.advance_to(T).unwrap();

    // The stencil transports tiny traces into analytically dry cells.
    // The last positive cell and a depth contour measure different things.
    let last = |threshold: f64| {
        let i = s.cells().iter().rposition(|q| q.h > threshold).unwrap();
        (i + 1) as f64 * grid.dx()
    };
    let front = X0 + 2. * (G * H).sqrt() * T;
    assert!(last(0.) > front + 5. * grid.dx());
    assert!(last(H * 1e-3) < front);
    let beyond = s.cells()[(front / grid.dx()).ceil() as usize..]
        .iter()
        .map(|q| q.h * grid.dx())
        .sum::<f64>();
    assert!(beyond > 0. && beyond < 1e-8 * X0 * H);
}
