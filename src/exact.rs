//! Exact cell averages for the two gate problems, until first wall contact.
use crate::{Scene, State, G, MAX_CELLS};
const X0: f64 = 0.5;
const LEFT: f64 = 0.08;
/// Analytic planar release into resting water or onto a dry bed.
#[derive(Debug, Clone, Copy)]
pub struct BreakSolution {
    right: f64,
    c: f64,
    tail: f64,
    front: f64,
    star: State,
}
impl BreakSolution {
    /// No planar solution is provided for a two-dimensional ripple.
    pub fn for_scene(scene: Scene) -> Option<Self> {
        let c = (G * LEFT).sqrt();
        let right = match scene {
            Scene::Ripple => return None,
            Scene::Dry => {
                return Some(Self {
                    right: 0.,
                    c,
                    tail: 2. * c,
                    front: 2. * c,
                    star: State::still(0.),
                })
            }
            Scene::Dam => 0.02,
        };
        let rarefaction = |h: f64| 2. * (c - (G * h).sqrt());
        let shock = |h: f64| (h - right) * (0.5 * G * (h + right) / (h * right)).sqrt();
        let (mut lo, mut hi) = (right, LEFT);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if rarefaction(m) > shock(m) {
                lo = m;
            } else {
                hi = m;
            }
        }
        let h = 0.5 * (lo + hi);
        let u = rarefaction(h);
        Some(Self {
            right,
            c,
            tail: u - (G * h).sqrt(),
            front: h * u / (h - right),
            star: State::moving(h, u, 0.),
        })
    }
    /// Time until either outer wave first reaches a wall.
    pub fn contact_time(self) -> f64 {
        (X0 / self.c).min((1. - X0) / self.front)
    }
    /// Shock speed or leading vacuum-edge speed.
    pub fn front_speed(self) -> f64 {
        self.front
    }
    /// One row of exact cell averages. Odd grids cut the initial jump.
    pub fn profile(self, nx: usize, time: f64) -> Option<Vec<State>> {
        if !(1..=MAX_CELLS).contains(&nx) || !(0.0..=self.contact_time()).contains(&time) {
            return None;
        }
        let n = nx as f64;
        if time == 0. {
            return Some(
                (0..nx)
                    .map(|i| {
                        let fraction = (n * X0 - i as f64).clamp(0., 1.);
                        State::still(fraction * LEFT + (1. - fraction) * self.right)
                    })
                    .collect(),
            );
        }
        Some(
            (0..nx)
                .map(|i| self.average(i as f64 / n, (i + 1) as f64 / n, time))
                .collect(),
        )
    }
    fn average(self, l: f64, r: f64, t: f64) -> State {
        let head = (X0 - self.c * t).clamp(l, r);
        let tail = (X0 + self.tail * t).clamp(l, r);
        let front = (X0 + self.front * t).clamp(l, r);
        let width = r - l;
        let mut h = LEFT * (head - l) + self.star.h * (front - tail) + self.right * (r - front);
        let mut hu = self.star.hu * (front - tail);
        // Two-point Gauss integration is exact for the quadratic depth and cubic discharge.
        if tail > head {
            let half = 0.5 * (tail - head);
            let mid = head + half;
            let delta = half / 3_f64.sqrt();
            for x in [mid - delta, mid + delta] {
                let xi = (x - X0) / t;
                let depth = (2. * self.c - xi).powi(2) / (9. * G);
                h += half * depth;
                hu += half * depth * (2. / 3.) * (self.c + xi);
            }
        }
        State {
            h: h / width,
            hu: hu / width,
            hv: 0.,
        }
    }
}
