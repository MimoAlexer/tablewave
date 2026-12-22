//! Compare complete independent trajectories at 41 output times.
use std::io::{self, Write};
use tablewave::{BreakSolution, Engine, Frame, Scene, Solver};
fn verify(a: &Solver, b: &Frame<'_>) -> Result<(), String> {
    let direct = [a.time(), a.last_dt(), a.last_courant()].map(f64::to_bits);
    let observed = [b.time, b.last_dt, b.last_courant].map(f64::to_bits);
    if a.grid() != b.grid
        || direct != observed
        || a.steps() != b.steps
        || b.rows().len() != a.grid().ny()
        || b.rows().iter().any(|row| row.len() != a.grid().nx())
    {
        return Err(format!("different grids or clocks at t={}", a.time()));
    }
    for (k, (p, q)) in a
        .cells()
        .iter()
        .zip(b.rows().iter().copied().flatten())
        .enumerate()
    {
        if [p.h, p.hu, p.hv].map(f64::to_bits) != [q.h, q.hu, q.hv].map(f64::to_bits) {
            return Err(format!(
                "field mismatch at t={}, cell {k}: {p:?} vs {q:?}",
                a.time()
            ));
        }
    }
    Ok(())
}
fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let n = args
        .next()
        .unwrap_or_else(|| "128".into())
        .parse::<usize>()
        .map_err(|_| "bad grid side")?;
    let workers = args
        .next()
        .unwrap_or_else(|| "4".into())
        .parse::<usize>()
        .map_err(|_| "bad worker count")?;
    if !(16..=2048).contains(&n) || !(1..=64.min(n)).contains(&workers) || args.next().is_some() {
        return Err(
            "usage: trajectory [grid-side from 16 to 2048] [workers from 1 to min(rows,64)]".into(),
        );
    }
    let mut out = io::BufWriter::new(io::stdout().lock());
    writeln!(out,"scene,n,workers,frame,time_s,steps,last_courant,volume_m3,relative_volume_drift,min_h_m,max_h_m,max_speed_m_s,available_fraction,relative_l1_h,relative_l1_hu,matched_cells").map_err(|e|e.to_string())?;
    for scene in [Scene::Ripple, Scene::Dam, Scene::Dry] {
        let mut reference = scene.solver(n, n)?;
        let mut fast = scene.solver(n, n)?;
        let initial = reference.diagnostics();
        let analytic = BreakSolution::for_scene(scene);
        let times: Vec<_> = (0..=40).map(|k| 0.8 * (k as f64 / 40.)).collect();
        fast.visit_times(&times,Engine::Fast(workers),|frame,view|{
            let t=times[frame];
            reference.advance_to(t)?;
            verify(&reference,view)?;
            let d=reference.diagnostics();
            let drift=(d.volume-initial.volume)/initial.volume;
            let fraction=d.available/initial.available;
            if !drift.is_finite()||drift.abs()>1e-11||d.min_depth<0.||!fraction.is_finite()||fraction>1.+1e-10||reference.last_courant()>tablewave::CFL{
                return Err(format!("invalid {scene} trajectory at t={t}"));
            }
            let errors=if let Some(exact)=analytic.and_then(|s|s.profile(n,t)){
                let (mut dh,mut dq,mut h,mut q)=(0.,0.,0.,0.);
                for (u,v) in reference.cells()[..n].iter().zip(&exact){
                    dh+=(u.h-v.h).abs();dq+=(u.hu-v.hu).abs();h+=v.h;q+=v.hu.abs();
                }
                let discharge=if q>0.{format!("{:.10e}",dq/q)}else{String::new()};
                format!("{:.10e},{discharge}",dh/h)
            }else{",".into()};
            writeln!(out,"{scene},{n},{workers},{frame},{t},{},{:.9},{:.14e},{drift:.8e},{:.10e},{:.10e},{:.10e},{fraction:.12},{errors},{}",reference.steps(),reference.last_courant(),d.volume,d.min_depth,d.max_depth,d.max_speed,n*n).map_err(|e|e.to_string())?;
            out.flush().map_err(|e| e.to_string())
        })?;
        fast.visit_times(&[0.8], Engine::Reference, |_, view| {
            verify(&reference, view)
        })?;
        eprintln!(
            "{scene} {n}²: matched all 41 frames over {} steps",
            reference.steps()
        );
    }
    Ok(())
}
