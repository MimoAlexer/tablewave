//! Stream two primitive rows per worker, sharing interior face fluxes.
//! Workers read the old time level only and own disjoint output bands.
use crate::{step_limit, Grid, Solver, State, G};
use std::{
    sync::{mpsc, RwLock},
    thread,
};

#[derive(Default, Clone, Copy)]
struct Sample {
    q: State,
    u: f64,
    v: f64,
    p: f64,
    ax: f64,
    ay: f64,
}
impl Sample {
    #[inline]
    fn new(q: State) -> Self {
        // Define a vacuum to have positive zero velocity even after reflection.
        let wet = q.h != 0.;
        let height = if wet { q.h } else { 1. };
        let u = if wet { q.hu } else { 0. } / height;
        let v = if wet { q.hv } else { 0. } / height;
        let c = (G * q.h).sqrt();
        Self {
            q,
            u,
            v,
            p: 0.5 * G * q.h * q.h,
            ax: u.abs() + c,
            ay: v.abs() + c,
        }
    }
    fn mirror_x(mut self) -> Self {
        self.q.hu = -self.q.hu;
        if self.q.h != 0. {
            self.u = -self.u;
        }
        self
    }
    fn mirror_y(mut self) -> Self {
        self.q.hv = -self.q.hv;
        if self.q.h != 0. {
            self.v = -self.v;
        }
        self
    }
}
#[inline]
fn flux_x(l: Sample, r: Sample) -> State {
    let a = if l.ax > r.ax { l.ax } else { r.ax };
    State {
        h: 0.5 * (l.q.hu + r.q.hu - a * (r.q.h - l.q.h)),
        hu: 0.5 * ((l.q.hu * l.u + l.p) + (r.q.hu * r.u + r.p) - a * (r.q.hu - l.q.hu)),
        hv: 0.5 * (l.q.hv * l.u + r.q.hv * r.u - a * (r.q.hv - l.q.hv)),
    }
}
#[inline]
fn flux_y(b: Sample, t: Sample) -> State {
    let a = if b.ay > t.ay { b.ay } else { t.ay };
    State {
        h: 0.5 * (b.q.hv + t.q.hv - a * (t.q.h - b.q.h)),
        hu: 0.5 * (b.q.hu * b.v + t.q.hu * t.v - a * (t.q.hu - b.q.hu)),
        hv: 0.5 * ((b.q.hv * b.v + b.p) + (t.q.hv * t.v + t.p) - a * (t.q.hv - b.q.hv)),
    }
}
#[derive(Default, Clone, Copy)]
struct Speeds {
    x: f64,
    y: f64,
}
impl Speeds {
    fn merge(&mut self, other: Self) {
        self.x = self.x.max(other.x);
        self.y = self.y.max(other.y);
    }
}
#[derive(Clone, Copy)]
struct Step {
    level: usize,
    dt: f64,
    more: bool,
}
struct Scratch {
    current: Vec<Sample>,
    next: Vec<Sample>,
    xs: Vec<State>,
    south: Vec<State>,
}
impl Scratch {
    fn new(nx: usize) -> Self {
        Self {
            current: vec![Sample::default(); nx],
            next: vec![Sample::default(); nx],
            xs: vec![State::default(); nx + 1],
            south: vec![State::default(); nx],
        }
    }
    fn update(&mut self, grid: Grid, step: Step, band: Band<'_>) -> Result<Speeds, String> {
        let nx = grid.nx;
        let (rx, ry) = (step.dt / grid.dx, step.dt / grid.dy);
        let mut speeds = Speeds::default();
        let Band {
            start,
            prev,
            old,
            after,
            next,
        } = band;
        for i in 0..nx {
            let sample = Sample::new(old[i]);
            let bottom = match prev {
                Some(p) => Sample::new(p[i]),
                None => sample.mirror_y(),
            };
            self.current[i] = sample;
            self.south[i] = flux_y(bottom, sample);
        }
        let xs = &mut self.xs[..nx + 1];
        let south = &mut self.south[..nx];
        for (j, out) in next.chunks_exact_mut(nx).enumerate() {
            let row = &self.current[..nx];
            let north = &mut self.next[..nx];
            let top = old.get((j + 1) * nx..(j + 2) * nx).or(after);
            if let Some(line) = top {
                for (p, &q) in north.iter_mut().zip(line) {
                    *p = Sample::new(q);
                }
            } else {
                for (p, &q) in north.iter_mut().zip(row) {
                    *p = q.mirror_y();
                }
            }
            // A common x face contributes to each of its neighbouring cells.
            xs[0] = flux_x(row[0].mirror_x(), row[0]);
            for i in 1..nx {
                xs[i] = flux_x(row[i - 1], row[i]);
            }
            xs[nx] = flux_x(row[nx - 1], row[nx - 1].mirror_x());
            for i in 0..nx {
                let (west, east) = (xs[i], xs[i + 1]);
                let top = flux_y(row[i], north[i]);
                let bottom = south[i];
                let q = row[i].q;
                let new = State {
                    h: q.h - rx * (east.h - west.h) - ry * (top.h - bottom.h),
                    hu: q.hu - rx * (east.hu - west.hu) - ry * (top.hu - bottom.hu),
                    hv: q.hv - rx * (east.hv - west.hv) - ry * (top.hv - bottom.hv),
                };
                out[i] = new;
                south[i] = top;
            }
            // Validate every candidate. On the last step omit unused wave speeds.
            for (i, q) in out.iter().enumerate() {
                if !((q.h > 0.) & q.h.is_finite() & q.hu.is_finite() & q.hv.is_finite()) {
                    q.validate(start + j * nx + i)?;
                }
                if step.more {
                    let s = Sample::new(*q);
                    speeds.x = speeds.x.max(s.ax);
                    speeds.y = speeds.y.max(s.ay);
                }
            }
            std::mem::swap(&mut self.current, &mut self.next);
        }
        Ok(speeds)
    }
}
struct Band<'a> {
    start: usize,
    prev: Option<&'a [State]>,
    old: &'a [State],
    after: Option<&'a [State]>,
    next: &'a mut [State],
}
#[derive(Clone, Copy)]
pub(crate) enum Goal {
    Time(f64),
    Steps(usize),
}
struct Progress {
    goal: Goal,
    time: f64,
    done: usize,
    last: f64,
    courant: f64,
    limit: f64,
}
impl Progress {
    fn next(&self) -> Result<Option<Step>, String> {
        let cap = match self.goal {
            Goal::Steps(n) if self.done < n => 1.,
            Goal::Time(t) if self.time < t => t - self.time,
            _ => return Ok(None),
        };
        let dt = cap.min(self.limit);
        if self.time + dt <= self.time || !(self.time + dt).is_finite() {
            return Err("time cannot advance in floating point".into());
        }
        let more = match self.goal {
            Goal::Steps(n) => self.done + 1 < n,
            Goal::Time(t) => dt != cap && self.time + dt < t,
        };
        Ok(Some(Step {
            level: self.done % 2,
            dt,
            more,
        }))
    }
    fn commit(&mut self, step: Step, speeds: Speeds, grid: Grid) -> Result<(), String> {
        let dt = step.dt;
        self.last = dt;
        self.courant = crate::CFL * (dt / self.limit);
        self.done += 1;
        self.time = match self.goal {
            Goal::Time(t) if dt == t - self.time => t,
            _ => self.time + dt,
        };
        if step.more {
            self.limit = step_limit(grid, speeds.x, speeds.y)?;
        }
        Ok(())
    }
}
/// Locks protect whole bands. Workers read only the old level, and hold
/// exclusive access to their own output rows. No locks cross a phase boundary.
struct Planes<'a> {
    rows: [Vec<RwLock<&'a mut [State]>>; 2],
    grid: Grid,
}
fn split(v: &mut [State], grid: Grid, workers: usize) -> Vec<RwLock<&mut [State]>> {
    let mut bands = Vec::with_capacity(workers);
    let mut rest = v;
    for id in 0..workers {
        let rows = grid.ny / workers + usize::from(id < grid.ny % workers);
        let (this, tail) = rest.split_at_mut(rows * grid.nx);
        bands.push(RwLock::new(this));
        rest = tail;
    }
    bands
}
impl Planes<'_> {
    fn update(&self, id: usize, step: Step, scratch: &mut Scratch) -> Result<Speeds, String> {
        let old = &self.rows[step.level];
        let nx = self.grid.nx;
        let start = (id * (self.grid.ny / old.len()) + id.min(self.grid.ny % old.len())) * nx;
        let prev = (id > 0).then(|| old[id - 1].read().unwrap());
        let current = old[id].read().unwrap();
        let after = old.get(id + 1).map(|lock| lock.read().unwrap());
        let mut dest = self.rows[1 - step.level][id].write().unwrap();
        scratch.update(
            self.grid,
            step,
            Band {
                start,
                old: &current,
                next: &mut dest,
                prev: prev.as_ref().map(|p| &p[p.len() - nx..]),
                after: after.as_ref().map(|p| &p[..nx]),
            },
        )
    }
}
fn parallel(
    s: &mut Solver,
    progress: &mut Progress,
    workers: usize,
    mut series: Option<Series<'_>>,
) -> Result<(), String> {
    let initial_steps = s.steps;
    let g = s.grid;
    let planes = Planes {
        grid: g,
        rows: [
            split(&mut s.cells, g, workers),
            split(&mut s.next, g, workers),
        ],
    };
    let planes = &planes;
    thread::scope(|scope| -> Result<(), String> {
        let mut links = Vec::new();
        for id in 1..workers {
            let (send, accept) = mpsc::channel();
            let (reply, receive) = mpsc::channel();
            thread::Builder::new()
                .spawn_scoped(scope, move || {
                    let mut scratch = Scratch::new(g.nx);
                    while let Ok(step) = accept.recv() {
                        let result = planes.update(id, step, &mut scratch);
                        if reply.send(result).is_err() {
                            break;
                        }
                    }
                })
                .map_err(|e| format!("cannot start worker {id}: {e}"))?;
            links.push((send, receive));
        }
        let mut mine = Scratch::new(g.nx);
        loop {
            let has_later = series
                .as_ref()
                .is_some_and(|out| out.index + 1 < out.times.len());
            let mut latest = Speeds::default();
            while let Some(step) = progress.next()? {
                let work = Step {
                    more: step.more || has_later,
                    ..step
                };
                for (tx, _) in &links {
                    tx.send(work).map_err(|_| "worker stopped")?;
                }
                let mut speeds = planes.update(0, work, &mut mine)?;
                for (_, rx) in &links {
                    speeds.merge(rx.recv().map_err(|_| "worker stopped")??);
                }
                progress.commit(step, speeds, g)?;
                latest = speeds;
            }
            let Some(out) = series.as_mut() else {
                return Ok(());
            };
            // Every worker is idle while the visitor observes this committed level.
            let guards: Vec<_> = planes.rows[progress.done % 2]
                .iter()
                .map(|r| r.read().unwrap())
                .collect();
            let frame = crate::Frame {
                grid: g,
                time: progress.time,
                steps: initial_steps + progress.done as u64,
                last_dt: progress.last,
                last_courant: progress.courant,
                rows: guards
                    .iter()
                    .flat_map(|band| band.chunks_exact(g.nx))
                    .collect(),
            };
            loop {
                (out.visit)(out.index, &frame)?;
                out.index += 1;
                let Some(&t) = out.times.get(out.index) else {
                    return Ok(());
                };
                if t > progress.time {
                    progress.goal = Goal::Time(t);
                    progress.limit = step_limit(g, latest.x, latest.y)?;
                    break;
                }
            }
        }
    })
}
fn serial(s: &mut Solver, progress: &mut Progress) -> Result<(), String> {
    let mut scratch = Scratch::new(s.grid.nx);
    while let Some(step) = progress.next()? {
        let (old, next) = if step.level == 0 {
            (&s.cells, &mut s.next)
        } else {
            (&s.next, &mut s.cells)
        };
        let speeds = scratch.update(
            s.grid,
            step,
            Band {
                start: 0,
                prev: None,
                old,
                after: None,
                next,
            },
        )?;
        progress.commit(step, speeds, s.grid)?;
    }
    Ok(())
}
pub(crate) fn check_workers(grid: Grid, workers: usize) -> Result<(), String> {
    if !(1..=grid.ny.min(64)).contains(&workers) {
        return Err(format!("workers must be in 1..={}", grid.ny.min(64)));
    }
    Ok(())
}
type Visit<'a> = &'a mut dyn FnMut(usize, &crate::Frame<'_>) -> Result<(), String>;
struct Series<'a> {
    times: &'a [f64],
    index: usize,
    visit: Visit<'a>,
}
pub(crate) fn visit(
    s: &mut Solver,
    workers: usize,
    times: &[f64],
    index: usize,
    visit: Visit<'_>,
) -> Result<(), String> {
    let goal = Goal::Time(times[index]);
    advance(
        s,
        workers,
        goal,
        Some(Series {
            times,
            index,
            visit,
        }),
    )
}
pub(crate) fn run(s: &mut Solver, workers: usize, goal: Goal) -> Result<(), String> {
    check_workers(s.grid, workers)?;
    advance(s, workers, goal, None)
}
/// Reconcile buffer parity on every exit including unwinding or an early error.
struct Batch<'a> {
    solver: &'a mut Solver,
    progress: Progress,
}
impl Drop for Batch<'_> {
    fn drop(&mut self) {
        let s = &mut self.solver;
        let progress = &self.progress;
        if progress.done % 2 != 0 {
            std::mem::swap(&mut s.cells, &mut s.next);
        }
        s.time = progress.time;
        s.steps += progress.done as u64;
        s.last_dt = progress.last;
        s.last_courant = progress.courant;
    }
}
fn advance(
    s: &mut Solver,
    workers: usize,
    goal: Goal,
    series: Option<Series<'_>>,
) -> Result<(), String> {
    if matches!(goal,Goal::Time(t) if !t.is_finite() || t<s.time) {
        return Err("target must be finite and cannot precede current time".into());
    }
    if matches!(goal,Goal::Time(t) if t==s.time) || matches!(goal, Goal::Steps(0)) {
        return Ok(());
    }
    let progress = Progress {
        goal,
        time: s.time,
        done: 0,
        last: s.last_dt,
        courant: s.last_courant,
        limit: s.dt_limit()?,
    };
    let mut batch = Batch {
        solver: s,
        progress,
    };
    if workers == 1 {
        serial(batch.solver, &mut batch.progress)
    } else {
        parallel(batch.solver, &mut batch.progress, workers, series)
    }
}
