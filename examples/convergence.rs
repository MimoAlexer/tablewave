//! Refinement of both planar gate problems, without frame I/O.
use tablewave::{BreakSolution, Grid, Scene, Solver, State};
fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let finest = args
        .next()
        .unwrap_or_else(|| "1024".into())
        .parse::<usize>()
        .map_err(|_| "expected the finest column count")?;
    if !(128..=16384).contains(&finest) || !finest.is_power_of_two() || args.next().is_some() {
        return Err("use a power of two from 128 through 16384".into());
    }
    println!("scene,nx,ny,width_m,time_s,steps,relative_l1_h,relative_l1_hu,observed_order_h,observed_order_hu,linf_h_m,min_h_m,relative_volume_drift");
    for (scene, ny, width, t, right) in [
        (Scene::Dam, 4, 0.125, 0.20, 0.02),
        (Scene::Dry, 2, 0.25, 0.18, 0.),
    ] {
        let solution = BreakSolution::for_scene(scene).unwrap();
        let mut previous: Option<(f64, f64)> = None;
        let mut nx = 128;
        while nx <= finest {
            let grid = Grid::new(nx, ny, 1., width)?;
            let mut s = Solver::new(grid, |x, _| {
                State::still(if x < 0.5 { 0.08 } else { right })
            })?;
            let volume0 = s.diagnostics().volume;
            s.advance_to(t)?;
            let exact = solution
                .profile(nx, t)
                .ok_or("wall contact invalidates the comparison")?;
            let (mut dh, mut dq, mut h, mut q, mut worst) = (0., 0., 0., 0., 0_f64);
            for line in s.cells().chunks_exact(nx) {
                for (u, v) in line.iter().zip(&exact) {
                    dh += (u.h - v.h).abs();
                    dq += (u.hu - v.hu).abs();
                    worst = worst.max((u.h - v.h).abs());
                    h += v.h;
                    q += v.hu.abs();
                    if u.hv != 0. {
                        return Err("a planar wave developed transverse discharge".into());
                    }
                }
            }
            let (eh, eq) = (dh / h, dq / q);
            let orders = if let Some((a, b)) = previous {
                if !(eh < a && eq < b) {
                    return Err(format!("error failed to decrease at {nx} columns"));
                }
                format!("{:.6},{:.6}", (a / eh).log2(), (b / eq).log2())
            } else {
                ",".into()
            };
            let d = s.diagnostics();
            let drift = (d.volume - volume0) / volume0;
            if !drift.is_finite() || drift.abs() > 1e-12 {
                return Err("volume check failed".into());
            }
            println!("{scene},{nx},{ny},{width},{t},{},{eh:.12e},{eq:.12e},{orders},{worst:.12e},{:.12e},{drift:.6e}",s.steps(),d.min_depth);
            previous = Some((eh, eq));
            nx *= 2;
        }
    }
    Ok(())
}
