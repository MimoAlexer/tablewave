//! Sweep planar releases on square cells with a single y row.
//! Keeping dy = dx preserves both terms in the square tray CFL rule.
use tablewave::{BreakSolution, Grid, Scene, Solver, State, G};
fn scan(n: usize) -> Result<(), String> {
    let grid = Grid::new(n, 1, 1., 1. / n as f64)?;
    let mut s = Solver::new(grid, |x, _| {
        let i = (x / grid.dx()) as usize;
        State::still(if i < n / 2 {
            0.08
        } else if n % 2 == 1 && i == n / 2 {
            0.04
        } else {
            0.
        })
    })?;
    let initial = s.diagnostics().volume;
    let mut peak_drift = 0_f64;
    let mut highest_speed = 0_f64;
    let mut min_h = f64::INFINITY;
    let mut positive_min = f64::INFINITY;
    let mut first_full = None;
    let mut edges = Vec::new();
    let mut wall = 0.;
    let solution = BreakSolution::for_scene(Scene::Dry).unwrap();
    for frame in 0..=20 {
        let t = 0.8 * (frame as f64 / 40.);
        s.advance_to(t)
            .map_err(|e| format!("N={n}, t={}, step {}: {e}", s.time(), s.steps()))?;
        let d = s.diagnostics();
        let drift = (d.volume - initial) / initial;
        if !drift.is_finite()
            || drift.abs() > 1e-11
            || d.min_depth < 0.
            || !d.max_speed.is_finite()
            || s.last_courant() > tablewave::CFL
            || d.momentum.1 != 0.
        {
            return Err(format!("invalid row at N={n}, t={t}"));
        }
        peak_drift = peak_drift.max(drift.abs());
        highest_speed = highest_speed.max(d.max_speed);
        min_h = min_h.min(d.min_depth);
        if d.dry_cells == 0 && first_full.is_none() {
            first_full = Some(t);
        }
        for q in s.cells() {
            if q.h > 0. {
                positive_min = positive_min.min(q.h);
            }
        }
        if frame == 10 {
            wall = s.cells()[n - 1].h;
            for h in [0., 1e-6, 1e-4, 1e-3] {
                let index = s
                    .cells()
                    .iter()
                    .rposition(|q| q.h > h)
                    .ok_or("threshold not reached")?;
                let edge = (index + 1) as f64 / n as f64;
                let exact = 0.5 + t * (solution.front_speed() - 3. * (G * h).sqrt());
                edges.push(format!("{edge:.10},{exact:.10}"));
            }
        }
    }
    let full = first_full.map(|t| format!("{t:.2}")).unwrap_or_default();
    println!("{n},{},{peak_drift:.8e},{min_h:.8e},{positive_min:.8e},{highest_speed:.8},{full},{wall:.8e},{}",s.steps(),edges.join(","));
    Ok(())
}
fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let max = args
        .next()
        .unwrap_or_else(|| "256".into())
        .parse::<usize>()
        .map_err(|_| "invalid size")?;
    if !(2..=2048).contains(&max) || args.next().is_some() {
        return Err("usage: dry_edge [max columns from 2 to 2048]".into());
    }
    println!("n,steps,peak_abs_volume_drift,min_h_m,min_positive_h_m,max_speed_m_s,first_full_frame_s,wall_h_at_020_m,edge_positive_m,exact_positive_m,edge_1um_m,exact_1um_m,edge_100um_m,exact_100um_m,edge_1mm_m,exact_1mm_m");
    for n in 2..=max {
        scan(n)?;
    }
    Ok(())
}
