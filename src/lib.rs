//! Tablewave solves the two-dimensional flat-bed shallow-water equations in a
//! rectangular, reflecting tray. Distances are in metres and time in seconds.
//!
//! ```
//! use tablewave::{Grid, Solver, State};
//! let grid = Grid::new(80, 16, 1., 0.2)?;
//! let mut tray = Solver::new(grid, |x, _| State::still(if x < 0.5 {0.08} else {0.02}))?;
//! let v0 = tray.diagnostics().volume;
//! tray.advance_to(0.2)?;
//! assert!((tray.diagnostics().volume - v0).abs() < 1e-14);
//! # Ok::<(), String>(())
//! ```
mod exact;
mod fast;
mod reference;
mod scenarios;

pub use exact::BreakSolution;
pub use scenarios::Scene;

/// Acceleration due to gravity in m/s².
pub const G: f64 = 9.81;
/// Fraction of the unsplit two-dimensional positivity limit.
pub const CFL: f64 = 0.8;
pub const MAX_CELLS: usize = 4_194_304;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    nx: usize,
    ny: usize,
    dx: f64,
    dy: f64,
}

impl Grid {
    pub fn new(nx: usize, ny: usize, length: f64, width: f64) -> Result<Self, String> {
        let count = nx.checked_mul(ny).ok_or("grid dimensions overflow")?;
        if count == 0 || count > MAX_CELLS {
            return Err(format!("grid must have 1 to {MAX_CELLS} cells"));
        }
        let dx = length / nx as f64;
        let dy = width / ny as f64;
        if [dx, dy, dx * dy]
            .iter()
            .any(|x| !x.is_normal() || *x <= 0.0)
        {
            return Err("cell dimensions and area must be finite normal positive numbers".into());
        }
        Ok(Self { nx, ny, dx, dy })
    }
    pub fn nx(self) -> usize {
        self.nx
    }
    pub fn ny(self) -> usize {
        self.ny
    }
    pub fn dx(self) -> f64 {
        self.dx
    }
    pub fn dy(self) -> f64 {
        self.dy
    }
    pub fn count(self) -> usize {
        self.nx * self.ny
    }
}

/// Conserved density vector (water depth and the two depth-integrated velocities).
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct State {
    pub h: f64,
    pub hu: f64,
    pub hv: f64,
}

impl State {
    pub const fn still(h: f64) -> Self {
        Self { h, hu: 0., hv: 0. }
    }
    pub fn moving(h: f64, u: f64, v: f64) -> Self {
        Self {
            h,
            hu: h * u,
            hv: h * v,
        }
    }
    pub fn velocity(self) -> (f64, f64) {
        if self.h == 0. {
            (0., 0.)
        } else {
            (self.hu / self.h, self.hv / self.h)
        }
    }
    fn validate(self, i: usize) -> Result<(), String> {
        if !self.h.is_finite()
            || self.h < 0.
            || !self.hu.is_finite()
            || !self.hv.is_finite()
            || (self.h == 0. && (self.hu != 0. || self.hv != 0.))
        {
            return Err(format!("invalid state in cell {i}: {self:?}"));
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Diagnostics {
    /// Water volume in m³. Mass is proportional to volume for constant density.
    pub volume: f64,
    /// Integral of kinetic plus potential energy divided by density in m⁵/s².
    pub energy: f64,
    /// Integral of kinetic energy divided by density.
    pub kinetic: f64,
    /// Disturbance energy above a flat tray of the same volume.
    pub available: f64,
    /// Integrated discharge in both coordinate directions, in m⁴/s.
    pub momentum: (f64, f64),
    pub min_depth: f64,
    pub max_depth: f64,
    pub max_speed: f64,
    pub dry_cells: usize,
}

#[derive(Default)]
struct Sum {
    value: f64,
    error: f64,
}
impl Sum {
    fn add(&mut self, x: f64) {
        let y = x - self.error;
        let t = self.value + y;
        self.error = (t - self.value) - y;
        self.value = t;
    }
}

/// Select the direct reference or an optimized row traversal.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Engine {
    /// The direct teaching implementation.
    #[default]
    Reference,
    /// Number of workers including the caller. One selects serial execution.
    Fast(usize),
}
impl Engine {
    /// Active compute threads.
    pub fn workers(self) -> usize {
        match self {
            Self::Reference => 1,
            Self::Fast(n) => n,
        }
    }
    /// Engine label in the benchmark CSV.
    pub fn name(self) -> &'static str {
        match self {
            Self::Reference => "reference",
            Self::Fast(_) => "fast",
        }
    }
}

/// Double-buffered integrator. A rejected step never replaces the last valid state.
pub struct Solver {
    grid: Grid,
    cells: Vec<State>,
    next: Vec<State>,
    time: f64,
    steps: u64,
    last_dt: f64,
    last_courant: f64,
}

impl Solver {
    /// The initializer receives cell-centre coordinates. x varies fastest in memory.
    pub fn new(grid: Grid, mut initial: impl FnMut(f64, f64) -> State) -> Result<Self, String> {
        let mut cells = Vec::with_capacity(grid.count());
        for j in 0..grid.ny {
            for i in 0..grid.nx {
                let s = initial((i as f64 + 0.5) * grid.dx, (j as f64 + 0.5) * grid.dy);
                s.validate(cells.len())?;
                cells.push(s);
            }
        }
        let next = vec![State::default(); grid.count()];
        Ok(Self {
            grid,
            cells,
            next,
            time: 0.,
            steps: 0,
            last_dt: 0.,
            last_courant: 0.,
        })
    }
    pub fn grid(&self) -> Grid {
        self.grid
    }
    pub fn cells(&self) -> &[State] {
        &self.cells
    }
    pub fn time(&self) -> f64 {
        self.time
    }
    pub fn steps(&self) -> u64 {
        self.steps
    }
    pub fn last_dt(&self) -> f64 {
        self.last_dt
    }
    /// Directional Courant sum of the last accepted step.
    pub fn last_courant(&self) -> f64 {
        self.last_courant
    }
    /// Integral measurements and extrema of the current state.
    pub fn diagnostics(&self) -> Diagnostics {
        measure(self.grid, self.cells.iter())
    }
    /// Visit a sequence of nondecreasing absolute times with one worker team.
    /// A rejected schedule changes nothing. A failed visitor retains the observed state.
    ///
    /// ```
    /// use tablewave::{Engine, Scene};
    /// let mut tray = Scene::Ripple.solver(32,32)?;
    /// let mut levels = vec![];
    /// tray.visit_times(&[0., 0.1, 0.2], Engine::Fast(2), |_,frame| {
    ///     levels.push(frame.rows()[16][16].h);
    ///     Ok(())
    /// })?;
    /// assert_eq!(levels.len(),3);
    /// # Ok::<(), String>(())
    /// ```
    pub fn visit_times(
        &mut self,
        times: &[f64],
        engine: Engine,
        mut visit: impl FnMut(usize, &Frame<'_>) -> Result<(), String>,
    ) -> Result<(), String> {
        if let Engine::Fast(n) = engine {
            fast::check_workers(self.grid, n)?;
        }
        let mut previous = self.time;
        for &t in times {
            if !t.is_finite() || t < previous {
                return Err(
                    "output times must be finite, nondecreasing and at or after current time"
                        .into(),
                );
            }
            previous = t;
        }
        for (index, &t) in times.iter().enumerate() {
            if let Engine::Fast(n) = engine {
                if n > 1 && t > self.time {
                    return fast::visit(self, n, times, index, &mut visit);
                }
            }
            self.advance_to_with(t, engine)?;
            let view = Frame {
                grid: self.grid,
                time: self.time,
                steps: self.steps,
                last_dt: self.last_dt,
                last_courant: self.last_courant,
                rows: self.cells.chunks_exact(self.grid.nx).collect(),
            };
            visit(index, &view)?;
        }
        Ok(())
    }
    /// Maximum permitted time step, or infinity for a completely empty tray.
    pub fn dt_limit(&self) -> Result<f64, String> {
        let (mut ax, mut ay) = (0.0_f64, 0.0_f64);
        for &s in &self.cells {
            let c = (G * s.h).sqrt();
            let (u, v) = s.velocity();
            ax = ax.max(u.abs() + c);
            ay = ay.max(v.abs() + c);
        }
        step_limit(self.grid, ax, ay)
    }
    /// Take one CFL step, possibly shortened by a positive finite cap.
    pub fn step(&mut self, cap: f64) -> Result<f64, String> {
        if !cap.is_finite() || cap <= 0. {
            return Err("time step cap must be positive and finite".into());
        }
        let limit = self.dt_limit()?;
        let dt = cap.min(limit);
        if self.time + dt <= self.time || !(self.time + dt).is_finite() {
            return Err("time cannot advance in floating point".into());
        }
        reference::update(self.grid, &self.cells, &mut self.next, dt)?;
        std::mem::swap(&mut self.cells, &mut self.next);
        self.time += dt;
        self.steps += 1;
        self.last_dt = dt;
        self.last_courant = CFL * (dt / limit);
        Ok(dt)
    }
    /// Land on a requested absolute output time, shortening the last step if needed.
    pub fn advance_to(&mut self, target: f64) -> Result<(), String> {
        if !target.is_finite() || target < self.time {
            return Err("target must be finite and cannot precede current time".into());
        }
        while self.time < target {
            let remaining = target - self.time;
            if self.step(remaining)? == remaining {
                self.time = target;
            }
        }
        Ok(())
    }
    /// Advance to one time, retaining earlier commits if any step fails.
    pub fn advance_to_with(&mut self, target: f64, engine: Engine) -> Result<(), String> {
        match engine {
            Engine::Reference => self.advance_to(target),
            Engine::Fast(n) => fast::run(self, n, fast::Goal::Time(target)),
        }
    }
    /// Advance a fixed number of steps using a single worker team.
    pub fn advance_steps_with(&mut self, count: usize, engine: Engine) -> Result<(), String> {
        match engine {
            Engine::Reference => self.advance_steps(count),
            Engine::Fast(n) => fast::run(self, n, fast::Goal::Steps(count)),
        }
    }
    /// Fixed work for benchmarks. Time still advances with the adaptive CFL rule.
    pub fn advance_steps(&mut self, count: usize) -> Result<(), String> {
        for _ in 0..count {
            self.step(1.0)?;
        }
        Ok(())
    }
}

fn step_limit(grid: Grid, ax: f64, ay: f64) -> Result<f64, String> {
    let rate = ax / grid.dx + ay / grid.dy;
    if !rate.is_finite() {
        return Err("nonfinite wave speed or CFL rate".into());
    }
    if rate == 0. {
        return Ok(f64::INFINITY);
    }
    let dt = CFL / rate;
    if dt <= 0. {
        return Err("time step underflow".into());
    }
    Ok(dt)
}

/// A read-only view of an accepted time level, borrowing the original grid.
pub struct Frame<'a> {
    /// Tray geometry.
    pub grid: Grid,
    /// Absolute simulated time in seconds.
    pub time: f64,
    /// Steps since initialization.
    pub steps: u64,
    /// Last accepted time increment.
    pub last_dt: f64,
    /// Last directional CFL sum.
    pub last_courant: f64,
    rows: Vec<&'a [State]>,
}
impl Frame<'_> {
    /// Bottom to top, with x increasing along each row.
    pub fn rows(&self) -> &[&[State]] {
        &self.rows
    }
    /// Same fixed summation order as Solver::diagnostics.
    pub fn diagnostics(&self) -> Diagnostics {
        measure(self.grid, self.rows.iter().copied().flatten())
    }
}

fn measure<'a>(grid: Grid, cells: impl Iterator<Item = &'a State> + Clone) -> Diagnostics {
    let mut d = Diagnostics {
        volume: 0.,
        energy: 0.,
        kinetic: 0.,
        available: 0.,
        momentum: (0., 0.),
        min_depth: f64::INFINITY,
        max_depth: 0.,
        max_speed: 0.,
        dry_cells: 0,
    };
    let mut volume = Sum::default();
    for s in cells.clone() {
        volume.add(s.h);
    }
    let mean = volume.value / grid.count() as f64;
    let (mut energy, mut kinetic, mut potential) = (Sum::default(), Sum::default(), Sum::default());
    let (mut px, mut py) = (Sum::default(), Sum::default());
    for &s in cells {
        let (u, v) = s.velocity();
        let k = 0.5 * (s.hu * u + s.hv * v);
        kinetic.add(k);
        // Measure the small disturbance directly to avoid cancellation.
        potential.add(0.5 * G * (s.h - mean).powi(2));
        energy.add(k + 0.5 * G * s.h * s.h);
        px.add(s.hu);
        py.add(s.hv);
        d.min_depth = d.min_depth.min(s.h);
        d.max_depth = d.max_depth.max(s.h);
        d.max_speed = d.max_speed.max(u.hypot(v));
        d.dry_cells += usize::from(s.h == 0.);
    }
    let area = grid.dx * grid.dy;
    d.volume = volume.value * area;
    d.energy = energy.value * area;
    d.kinetic = kinetic.value * area;
    d.available = (kinetic.value + potential.value) * area;
    d.momentum = (px.value * area, py.value * area);
    d
}
