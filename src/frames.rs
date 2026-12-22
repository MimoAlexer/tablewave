use std::{
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::Path,
};
use tablewave::{BreakSolution, Engine, Frame, Scene, State};

/// Depth increases from dark blue through teal to pale yellow.
fn colour(h: f64, (low, high): (f64, f64)) -> [u8; 3] {
    const STOPS: [[f64; 3]; 5] = [
        [10., 21., 56.],
        [26., 70., 113.],
        [20., 131., 148.],
        [96., 203., 175.],
        [255., 241., 165.],
    ];
    let t = ((h - low) / (high - low)).clamp(0., 1.) * 4.;
    let a = (t as usize).min(3);
    std::array::from_fn(|i| {
        (STOPS[a][i] + (t - a as f64) * (STOPS[a + 1][i] - STOPS[a][i])).round() as u8
    })
}

fn ppm(file: &Path, s: &Frame<'_>, range: (f64, f64)) -> io::Result<()> {
    let (nx, ny) = (s.grid.nx(), s.grid.ny());
    let mut out = BufWriter::new(File::create_new(file)?);
    writeln!(out, "P6\n{nx} {ny}\n255")?;
    // PPM reads from the top down. The solver stores y=0 at the bottom.
    for &row in s.rows().iter().rev() {
        for q in row {
            out.write_all(&colour(q.h, range))?;
        }
    }
    out.flush()
}

fn relative_l1(
    numerical: &[State],
    reference: &[State],
    component: fn(&State) -> f64,
) -> Option<f64> {
    let mut err = 0.;
    let mut total = 0.;
    for (q, r) in numerical.iter().zip(reference) {
        err += (component(q) - component(r)).abs();
        total += component(r).abs();
    }
    (total > 0.).then(|| err / total)
}
fn field(value: Option<f64>) -> String {
    value.map(|x| x.to_string()).unwrap_or_default()
}
fn write_series(
    scene: Scene,
    engine: Engine,
    n: usize,
    count: usize,
    duration: f64,
    path: &Path,
) -> io::Result<()> {
    let bytes = 3 * n as u64 * n as u64 * count as u64;
    if bytes > 1_000_000_000 {
        eprintln!(
            "Raw frames alone require {:.2} GB of disk space.",
            bytes as f64 / 1e9
        );
    }
    let mut s = scene.solver(n, n).map_err(io::Error::other)?;
    fs::create_dir(path)?;
    let mut summary = BufWriter::new(File::create_new(path.join("summary.csv"))?);
    let mut cut = BufWriter::new(File::create_new(path.join("centerline.csv"))?);
    let initial = s.diagnostics();
    let v0 = initial.volume;
    let analytic = BreakSolution::for_scene(scene);
    writeln!(
        summary,
        concat!(
            "frame,time_s,steps,last_dt_s,volume_m3,relative_volume_drift,min_h_m,max_h_m,",
            "max_speed_m_s,energy_per_density_m5_s2,dry_cells,scale_low_m,scale_high_m,",
            "last_courant,kinetic_m5_s2,available_m5_s2,available_fraction,",
            "momentum_x_m4_s,momentum_y_m4_s,relative_l1_h,relative_l1_hu,exact_front_x_m"
        )
    )?;
    writeln!(
        cut,
        "frame,time_s,x_m,y_m,h_m,hu_m2_s,hv_m2_s,exact_h_m,exact_hu_m2_s"
    )?;
    let (lo, hi) = scene.range();
    let j = n / 2;
    let y = (j as f64 + 0.5) * s.grid().dy();
    let mut worst = 0_f64;
    let times: Vec<_> = (0..count)
        .map(|id| duration * (id as f64 / (count - 1) as f64))
        .collect();
    let mut record = |id: usize, s: &Frame<'_>| -> io::Result<()> {
        let time = s.time;
        ppm(&path.join(format!("frame-{id:05}.ppm")), s, (lo, hi))?;
        let d = s.diagnostics();
        let drift = (d.volume - v0) / v0;
        worst = worst.max(drift.abs());
        let row = s.rows()[j];
        let profile = analytic.and_then(|solution| solution.profile(n, time));
        let h_error = profile.as_ref().and_then(|p| relative_l1(row, p, |q| q.h));
        let q_error = profile.as_ref().and_then(|p| relative_l1(row, p, |q| q.hu));
        let front = analytic
            .filter(|solution| time <= solution.contact_time())
            .map(|solution| 0.5 + time * solution.front_speed());
        let fraction = (initial.available > 0.).then(|| d.available / initial.available);
        write!(
            summary,
            "{id},{time},{},{},{},{drift},{},{},{},{},{},{lo},{hi}",
            s.steps,
            s.last_dt,
            d.volume,
            d.min_depth,
            d.max_depth,
            d.max_speed,
            d.energy,
            d.dry_cells
        )?;
        writeln!(
            summary,
            ",{},{},{},{},{},{},{},{},{}",
            s.last_courant,
            d.kinetic,
            d.available,
            field(fraction),
            d.momentum.0,
            d.momentum.1,
            field(h_error),
            field(q_error),
            field(front)
        )?;
        for (i, q) in row.iter().enumerate() {
            let x = (i as f64 + 0.5) * s.grid.dx();
            write!(cut, "{id},{time},{x},{y},{},{},{},", q.h, q.hu, q.hv)?;
            if let Some(p) = &profile {
                writeln!(cut, "{},{}", p[i].h, p[i].hu)?;
            } else {
                writeln!(cut, ",")?;
            }
        }
        Ok(())
    };
    s.visit_times(&times, engine, |id, frame| {
        record(id, frame).map_err(|e| e.to_string())
    })
    .map_err(io::Error::other)?;
    summary.flush()?;
    cut.flush()?;
    writeln!(io::stdout().lock(),"{scene}: {count} frames, {n}x{n}, {} steps, t={} s, peak |relative volume drift|={worst:.3e} at output times\n{}",s.steps(),s.time(),path.display())?;
    Ok(())
}
pub(crate) fn render(
    scene: Scene,
    engine: Engine,
    n: usize,
    count: usize,
    duration: f64,
    path: &Path,
) -> Result<(), String> {
    write_series(scene, engine, n, count, duration, path)
        .map_err(|e| format!("{}: {e}", path.display()))
}
