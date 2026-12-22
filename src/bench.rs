use std::{hint::black_box, time::Instant};
use tablewave::{Engine, Scene, Solver, State};

/// Simple deterministic fingerprint of the three conserved fields, in memory
/// order. Not a numerical error metric or a substitute for field comparisons.
fn fingerprint(s: &Solver) -> u64 {
    s.cells().iter().fold(0xcbf29ce484222325, |mut v, q| {
        for x in [q.h, q.hu, q.hv] {
            v = (v ^ x.to_bits()).wrapping_mul(0x100000001b3);
        }
        v
    })
}
struct Expected {
    cells: Vec<State>,
    time: f64,
    last: f64,
    courant: f64,
    steps: u64,
}
impl Expected {
    fn new(s: &Solver) -> Self {
        Self {
            cells: s.cells().to_vec(),
            time: s.time(),
            last: s.last_dt(),
            courant: s.last_courant(),
            steps: s.steps(),
        }
    }
    fn check(&self, s: &Solver) -> Result<(), String> {
        if s.time().to_bits() != self.time.to_bits()
            || s.last_dt().to_bits() != self.last.to_bits()
            || s.last_courant().to_bits() != self.courant.to_bits()
            || s.steps() != self.steps
            || s.cells().len() != self.cells.len()
        {
            return Err("clock, step count or grid mismatch".into());
        }
        for (i, (a, b)) in s.cells().iter().zip(&self.cells).enumerate() {
            if a.h.to_bits() != b.h.to_bits()
                || a.hu.to_bits() != b.hu.to_bits()
                || a.hv.to_bits() != b.hv.to_bits()
            {
                return Err(format!("mismatch in cell {i}: {a:?} vs {b:?}"));
            }
        }
        Ok(())
    }
}
fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    (values[(values.len() - 1) / 2] + values[values.len() / 2]) / 2.
}
pub(crate) fn measure(
    scene: Scene,
    n: usize,
    steps: usize,
    runs: usize,
    engines: &[Engine],
) -> Result<(), String> {
    if cfg!(debug_assertions) {
        eprintln!("Warning: debug build. Use cargo build --release to measure speed.");
    }
    for &engine in engines {
        let mut warm = scene.solver(n, n)?;
        warm.advance_steps_with(steps.min(10), engine)?;
        black_box(warm.cells());
    }
    crate::output(format_args!("scene,n,engine,workers,steps,trial,elapsed_ns,mcell_s,time_s,relative_volume_drift,min_h_m,fingerprint"))?;
    let mut samples = vec![Vec::with_capacity(runs); engines.len()];
    let mut expected: Option<Expected> = None;
    for round in 0..runs {
        for k in 0..engines.len() {
            let id = (k + round) % engines.len();
            let engine = engines[id];
            let mut s = scene.solver(n, n)?;
            let v0 = s.diagnostics().volume;
            let start = Instant::now();
            s.advance_steps_with(steps, engine)?;
            black_box(s.cells());
            let elapsed = start.elapsed().as_nanos();
            if elapsed == 0 {
                return Err("timer resolution too coarse, increase --steps".into());
            }
            let rate = n as f64 * n as f64 * steps as f64 * 1e3 / elapsed as f64;
            let key = fingerprint(&s);
            if let Some(reference) = &expected {
                reference
                    .check(&s)
                    .map_err(|e| format!("{engine:?} failed verification: {e}"))?;
            } else {
                expected = Some(Expected::new(&s));
            }
            let d = s.diagnostics();
            let drift = (d.volume - v0) / v0;
            crate::output(format_args!(
                "{scene},{n},{},{},{steps},{},{elapsed},{rate:.6},{},{drift},{},{key:016x}",
                engine.name(),
                engine.workers(),
                round + 1,
                s.time(),
                d.min_depth
            ))?;
            samples[id].push(rate);
        }
    }
    let rates: Vec<_> = samples.iter_mut().map(|v| median(v)).collect();
    for (engine, rate) in engines.iter().zip(&rates) {
        eprint!("{scene} {n}x{n} {engine:?}: median {rate:.3} million cell updates/s");
        if engines.len() > 1 {
            eprint!(" ({:.2}x reference, verified bitwise)", rate / rates[0]);
        }
        eprintln!();
    }
    Ok(())
}
