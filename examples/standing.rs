//! Measure the numerical damping of a small, two-dimensional standing wave.
//! cargo run --offline --locked --release --example standing -- 256
//!
//! No wave breaking or moving edge is needed to lose disturbance energy.
//! The nonlinear solver is checked against a three-term linear recurrence.
//! See docs/method.md for the projection and the limits of this comparison.
use std::f64::consts::{PI, SQRT_2, TAU};
use std::io::{self, Write};
use tablewave::{Engine, Grid, Solver, State, G};

const H: f64 = 0.04;
const A: f64 = 1e-6 * H;
const CYCLES: usize = 4;
const SAMPLES: usize = 8;

#[derive(Clone, Copy, Debug)]
struct Mode {
    surface: f64,
    flow: f64,
}
impl Mode {
    fn amplitude(self) -> f64 {
        self.surface.hypot(self.flow)
    }
    fn phase_error(self, cycles: f64) -> f64 {
        let (s, c) = (TAU * cycles).sin_cos();
        (self.flow * c - self.surface * s)
            .atan2(self.surface * c + self.flow * s)
            .to_degrees()
    }
    fn advance(&mut self, dt: f64, damping: f64, omega: f64) {
        let keep = 1. - dt * damping;
        let phase = dt * omega;
        *self = Mode {
            surface: keep * self.surface - phase * self.flow,
            flow: keep * self.flow + phase * self.surface,
        };
    }
}

fn project(s: &Solver, basis: &[(f64, f64)], c: f64) -> Mode {
    let n = basis.len();
    let (mut h, mut flow) = (0., 0.);
    for (j, row) in s.cells().chunks_exact(n).enumerate() {
        let (sy, cy) = basis[j];
        for (q, &(sx, cx)) in row.iter().zip(basis) {
            h += (q.h - H) * cx * cy;
            flow += q.hu * sx * cy + q.hv * cx * sy;
        }
    }
    let norm = A * (n * n) as f64 / 4.;
    Mode {
        surface: h / norm,
        flow: flow / (norm * c * SQRT_2),
    }
}

fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let n = args
        .next()
        .unwrap_or_else(|| "64".into())
        .parse::<usize>()
        .map_err(|_| "invalid grid side")?;
    let engine = match args.next() {
        None => Engine::Reference,
        Some(w) => Engine::Fast(w.parse::<usize>().map_err(|_| "invalid worker count")?),
    };
    if !(16..=2048).contains(&n)
        || !(1..=64.min(n)).contains(&engine.workers())
        || args.next().is_some()
    {
        return Err(
            "usage: standing [grid side from 16 to 2048 [workers from 1 to min(64, side)]]".into(),
        );
    }
    let c = (G * H).sqrt();
    let period = SQRT_2 / c;
    let grid = Grid::new(n, n, 1., 1.)?;
    let dx = grid.dx();
    let basis: Vec<_> = (0..n)
        .map(|i| (PI * (i as f64 + 0.5) * dx).sin_cos())
        .collect();
    let mut s = Solver::new(grid, |x, y| {
        State::still(H + A * (PI * x).cos() * (PI * y).cos())
    })?;
    let initial = s.diagnostics();
    let mut predicted = Mode {
        surface: 1.,
        flow: 0.,
    };
    let damping = 4. * c * (0.5 * PI * dx).sin().powi(2) / dx;
    let frequency = SQRT_2 * c * (PI * dx).sin() / dx;
    let mut out = io::BufWriter::new(io::stdout().lock());
    writeln!(out,"n,cycles,time_s,steps,amplitude,phase_error_deg,linearized_amplitude,linearized_phase_error_deg,projection_error,available_fraction,relative_volume_drift").map_err(|e| e.to_string())?;
    for frame in 0..=CYCLES * SAMPLES {
        let cycles = frame as f64 / SAMPLES as f64;
        let t = period * cycles;
        while s.time() < t {
            let cap = t - s.time();
            let dt = match engine {
                Engine::Reference => s.step(cap)?,
                Engine::Fast(_) => {
                    // Each multiplication below needs one accepted step length.
                    // The one-second benchmark cap is inactive at these meshes.
                    if cap <= s.dt_limit()? {
                        s.advance_to_with(t, engine)?;
                    } else {
                        s.advance_steps_with(1, engine)?;
                    }
                    s.last_dt()
                }
            };
            predicted.advance(dt, damping, frequency);
            if dt == cap {
                break;
            }
        }
        if (s.time() - t).abs() > 2. * f64::EPSILON * t {
            return Err(format!("time mismatch at {cycles} cycles"));
        }
        let m = project(&s, &basis, c);
        let error = (m.surface - predicted.surface).hypot(m.flow - predicted.flow);
        let d = s.diagnostics();
        let energy = d.available / initial.available;
        let drift = (d.volume - initial.volume) / initial.volume;
        if !error.is_finite()
            || error > 1e-4
            || !(0.0..=1.0000001).contains(&energy)
            || !drift.is_finite()
            || drift.abs() > 1e-11
            || (m.amplitude().powi(2) - energy).abs() > 1e-5
        {
            return Err(format!("failed mode check at {cycles} cycles, error={error:e}, energy={energy}, drift={drift:e}"));
        }
        writeln!(out,"{n},{cycles},{t:.12},{},{:.12},{:.10},{:.12},{:.10},{error:.9e},{energy:.12},{drift:.8e}",
            s.steps(),m.amplitude(),m.phase_error(cycles),predicted.amplitude(),predicted.phase_error(cycles)).map_err(|e| e.to_string())?;
        out.flush().map_err(|e| e.to_string())?;
    }
    Ok(())
}
