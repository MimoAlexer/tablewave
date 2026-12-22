//! Deliberately direct reference. Recompute all four oriented face fluxes from
//! the same immutable time level. The two users of a face call flux in the
//! same order, so the shared flux cancels in the global volume balance.
use crate::{Grid, State, G};

#[derive(Clone, Copy)]
enum Axis {
    X,
    Y,
}

fn physical(s: State, axis: Axis) -> (State, f64) {
    let (u, v) = s.velocity();
    let p = 0.5 * G * s.h * s.h;
    let c = (G * s.h).sqrt();
    match axis {
        Axis::X => (
            State {
                h: s.hu,
                hu: s.hu * u + p,
                hv: s.hv * u,
            },
            u.abs() + c,
        ),
        Axis::Y => (
            State {
                h: s.hv,
                hu: s.hu * v,
                hv: s.hv * v + p,
            },
            v.abs() + c,
        ),
    }
}

fn flux(l: State, r: State, axis: Axis) -> State {
    let (f, al) = physical(l, axis);
    let (g, ar) = physical(r, axis);
    let a = al.max(ar);
    State {
        h: 0.5 * (f.h + g.h - a * (r.h - l.h)),
        hu: 0.5 * (f.hu + g.hu - a * (r.hu - l.hu)),
        hv: 0.5 * (f.hv + g.hv - a * (r.hv - l.hv)),
    }
}

pub(crate) fn update(grid: Grid, old: &[State], next: &mut [State], dt: f64) -> Result<(), String> {
    let (nx, ny) = (grid.nx, grid.ny);
    let (rx, ry) = (dt / grid.dx, dt / grid.dy);
    for j in 0..ny {
        for i in 0..nx {
            let k = i + nx * j;
            let q = old[k];
            let mirror_x = State { hu: -q.hu, ..q };
            let mirror_y = State { hv: -q.hv, ..q };
            let w = flux(if i == 0 { mirror_x } else { old[k - 1] }, q, Axis::X);
            let e = flux(q, if i + 1 == nx { mirror_x } else { old[k + 1] }, Axis::X);
            let s = flux(if j == 0 { mirror_y } else { old[k - nx] }, q, Axis::Y);
            let n = flux(q, if j + 1 == ny { mirror_y } else { old[k + nx] }, Axis::Y);
            let new = State {
                h: q.h - rx * (e.h - w.h) - ry * (n.h - s.h),
                hu: q.hu - rx * (e.hu - w.hu) - ry * (n.hu - s.hu),
                hv: q.hv - rx * (e.hv - w.hv) - ry * (n.hv - s.hv),
            };
            new.validate(k)?;
            next[k] = new;
        }
    }
    Ok(())
}
