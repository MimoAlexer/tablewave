use crate::{Grid, Solver, State};
use std::{fmt, str::FromStr};

/// All examples use a synthetic one-metre square tabletop tray.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scene {
    Ripple,
    Dam,
    Dry,
}

impl Scene {
    pub fn solver(self, nx: usize, ny: usize) -> Result<Solver, String> {
        let grid = Grid::new(nx, ny, 1., 1.)?;
        Solver::new(grid, |x, y| {
            State::still(match self {
                Self::Ripple => {
                    let r2 = (x - 0.5).powi(2) + (y - 0.5).powi(2);
                    0.04 + 0.012 * (-r2 / (2. * 0.055_f64.powi(2))).exp()
                }
                Self::Dam | Self::Dry => {
                    // Average across a cut column on odd meshes. Comparing
                    // a floating midpoint to 0.5 can bias the initial volume.
                    let i = (x / grid.dx()) as usize;
                    let right = if self == Self::Dam { 0.02 } else { 0. };
                    if i < nx / 2 {
                        0.08
                    } else if nx % 2 == 1 && i == nx / 2 {
                        0.5 * (0.08 + right)
                    } else {
                        right
                    }
                }
            })
        })
    }
    /// Fixed colour range (metres) shared by every frame of a sequence.
    pub fn range(self) -> (f64, f64) {
        match self {
            Self::Ripple => (0.037, 0.043),
            Self::Dam | Self::Dry => (0., 0.08),
        }
    }
}
impl fmt::Display for Scene {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Ripple => "ripple",
            Self::Dam => "dam",
            Self::Dry => "dry",
        })
    }
}
impl FromStr for Scene {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "ripple" => Ok(Self::Ripple),
            "dam" => Ok(Self::Dam),
            "dry" => Ok(Self::Dry),
            _ => Err("choose ripple, dam or dry".into()),
        }
    }
}
