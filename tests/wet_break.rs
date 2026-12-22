//! Independent wet-bed Riemann solution. Compute wave speeds from the jump
//! relations and integrate each smooth section exactly (Simpson's rule).
use tablewave::{Grid, Solver, State, G};

const LEFT: f64 = 0.08;
const RIGHT: f64 = 0.02;
const T: f64 = 0.2;
const X0: f64 = 0.5;

struct Exact {
    c_left: f64,
    h_star: f64,
    u_star: f64,
    shock: f64,
}
impl Exact {
    fn new() -> Self {
        let c_left = (G * LEFT).sqrt();
        // The left rarefaction and right shock give two expressions
        // for velocity, decreasing and increasing in h respectively.
        let fan_u = |h: f64| 2.0 * (c_left - (G * h).sqrt());
        let shock_u = |h: f64| (h - RIGHT) * (0.5 * G * (1.0 / h + 1.0 / RIGHT)).sqrt();
        let (mut low, mut high) = (RIGHT, LEFT);
        for _ in 0..64 {
            let h = low + 0.5 * (high - low);
            if fan_u(h) > shock_u(h) {
                low = h;
            } else {
                high = h;
            }
        }
        let h_star = low + 0.5 * (high - low);
        let u_star = fan_u(h_star);
        let shock = h_star * u_star / (h_star - RIGHT);
        let tail = u_star - (G * h_star).sqrt();
        let jump = h_star * u_star * u_star + 0.5 * G * (h_star * h_star - RIGHT * RIGHT);
        assert!((shock * h_star * u_star - jump).abs() < 1e-14);
        assert!(-c_left < tail && tail < shock);
        assert!(T * c_left < X0 && X0 + T * shock < 1.);
        Self {
            c_left,
            h_star,
            u_star,
            shock,
        }
    }
    // Split at the fan edges and shock. Inside the fan h and hu are
    // polynomials of degree two and three in xi, respectively.
    fn average(&self, x_left: f64, x_right: f64) -> (f64, f64) {
        let l = (x_left - X0) / T;
        let r = (x_right - X0) / T;
        let a = (-self.c_left).clamp(l, r);
        let b = (self.u_star - (G * self.h_star).sqrt()).clamp(l, r);
        let s = self.shock.clamp(l, r);
        let fan = |xi: f64| {
            let c = (2. * self.c_left - xi) / 3.;
            let h = c * c / G;
            (h, h * (2. / 3.) * (self.c_left + xi))
        };
        let (ha, qa) = fan(a);
        let (hm, qm) = fan(a + 0.5 * (b - a));
        let (hb, qb) = fan(b);
        let w = (b - a) / 6.;
        let h = (a - l) * LEFT + w * (ha + 4. * hm + hb) + (s - b) * self.h_star + (r - s) * RIGHT;
        let q = w * (qa + 4. * qm + qb) + (s - b) * self.h_star * self.u_star;
        (h / (r - l), q / (r - l))
    }
}
fn errors_at(nx: usize, exact: &Exact) -> (f64, f64) {
    let ny = 4;
    let grid = Grid::new(nx, ny, 1., 0.125).unwrap();
    let mut solver =
        Solver::new(grid, |x, _| State::still(if x < X0 { LEFT } else { RIGHT })).unwrap();
    solver.advance_to(T).unwrap();
    let cells = solver.cells();
    assert_eq!(cells.len(), nx * ny);
    let dx = 1. / nx as f64;
    let (mut int_h, mut int_q) = (0., 0.);
    let (mut err_h, mut err_q) = (0., 0.);
    for i in 0..nx {
        let (h, q) = exact.average(i as f64 * dx, (i + 1) as f64 * dx);
        int_h += h * dx;
        int_q += q * dx;
        for j in 0..ny {
            let v = &cells[j * nx + i];
            assert!(v.h.is_finite() && v.h > 0. && v.hu.is_finite());
            assert!(v.hv.abs() < 1e-13);
            assert!((v.h - cells[i].h).abs() < 1e-13);
            assert!((v.hu - cells[i].hu).abs() < 1e-13);
            err_h += (v.h - h).abs();
            err_q += (v.hu - q).abs();
        }
    }
    // Before wall interaction, net pressure force is constant.
    let mass = X0 * LEFT + (1. - X0) * RIGHT;
    let impulse = 0.5 * G * (LEFT * LEFT - RIGHT * RIGHT) * T;
    assert!((int_h - mass).abs() < 1e-13);
    assert!((int_q - impulse).abs() < 1e-13);
    let scale = dx / ny as f64;
    let errors = (err_h * scale / mass, err_q * scale / impulse);
    eprintln!("wet nx={nx} relative L1(h, hu) = {errors:?}");
    errors
}
#[test]
fn wet_break_converges_to_exact_cell_averages() {
    let exact = Exact::new();
    let errors = [128, 256, 512].map(|nx| errors_at(nx, &exact));
    for pair in errors.windows(2) {
        assert!(
            pair[1].0 < pair[0].0 && pair[1].1 < pair[0].1,
            "expected decreasing relative L1 errors: {errors:?}"
        );
    }
    // A first-order scheme smears the shock. Require substantial refinement
    // without demanding a full factor of two or pointwise convergence.
    let (h, q) = errors[2];
    assert!(
        h < 0.65 * errors[0].0 && q < 0.65 * errors[0].1,
        "{errors:?}"
    );
    assert!(h < 0.008 && q < 0.04, "{errors:?}");
}

#[test]
fn exported_wet_profiles_match_independent_simpson_integrals() {
    use tablewave::{BreakSolution, Scene};

    let solution = BreakSolution::for_scene(Scene::Dam).unwrap();
    let exact = Exact::new();
    for nx in [17, 128, 511] {
        let row = solution.profile(nx, T).unwrap();
        assert_eq!(row.len(), nx);
        let dx = 1. / nx as f64;
        for (i, cell) in row.iter().enumerate() {
            let (h, hu) = exact.average(i as f64 * dx, (i + 1) as f64 * dx);
            assert!((cell.h - h).abs() < 5e-13, "h at nx={nx}, i={i}");
            assert!((cell.hu - hu).abs() < 5e-13, "hu at nx={nx}, i={i}");
            assert_eq!(cell.hv, 0.);
        }
    }
}
