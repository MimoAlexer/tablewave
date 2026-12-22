mod bench;
mod frames;

use std::{
    env, fmt,
    io::{self, Write},
    path::PathBuf,
    process::ExitCode,
};
use tablewave::{Engine, Scene};

const USAGE: &str = "Tablewave • synthetic tabletop shallow-water lab
  tablewave demo SCENE [--size N] [--frames F] [--duration SEC] [--out DIR] [--workers W]
  tablewave bench SCENE [--size N] [--steps S] [--runs R] [--workers W | --compare 1,2,4]

SCENE is ripple, dam (wet right side) or dry (empty right side).
Grid side N defaults to 128. The square tray is one metre on each side.
Demo writes 41 frames over 0.8 seconds, including t=0, into a NEW
frames-SCENE folder. The folder contains P6 PPM images, summary.csv and
centerline.csv. Benchmark runs 40 adaptive steps per trial, 7 trials by
default, and prints CSV to stdout. Use a release build for timings.
The default engine is the CPU reference. --workers selects the fast path
(1 = serial, 2..64 = parallel, at most N). --compare adds the reference,
rotates the trial order and checks every conserved field and the clock.";

fn integer(name: &str, s: &str, min: usize, max: usize) -> Result<usize, String> {
    s.parse::<usize>()
        .ok()
        .filter(|v| (min..=max).contains(v))
        .ok_or_else(|| format!("{name} must be an integer in {min}..={max}"))
}

fn output(line: fmt::Arguments<'_>) -> Result<(), String> {
    writeln!(io::stdout().lock(), "{line}")
        .map_err(|e| format!("cannot write standard output: {e}"))
}
fn run() -> Result<(), String> {
    let mut args = env::args().skip(1);
    let cmd = args.next().unwrap_or_else(|| "--help".into());
    if matches!(cmd.as_str(), "--help" | "-h" | "help") {
        return output(format_args!("{USAGE}"));
    }
    if cmd == "--version" {
        return output(format_args!("tablewave {}", env!("CARGO_PKG_VERSION")));
    }
    let demo = match cmd.as_str() {
        "demo" => true,
        "bench" => false,
        _ => return Err(format!("unknown command {cmd}")),
    };
    let scene = args.next().ok_or("missing scene")?.parse::<Scene>()?;
    let (mut n, mut count, mut duration, mut steps, mut runs) = (128, 41, 0.8, 40, 7);
    let mut out = PathBuf::from(format!("frames-{scene}"));
    let mut engines = vec![Engine::Reference];
    let mut seen = std::collections::HashSet::new();
    while let Some(key) = args.next() {
        if !seen.insert(key.clone()) {
            return Err(format!("duplicate option {key}"));
        }
        let value = args
            .next()
            .filter(|v| !v.starts_with("--") && !v.is_empty())
            .ok_or_else(|| format!("missing value for {key}"))?;
        match key.as_str() {
            "--size" => n = integer(&key, &value, 2, 2048)?,
            "--out" if demo => out = PathBuf::from(value),
            "--workers" if !seen.contains("--compare") => {
                engines = vec![Engine::Fast(integer(&key, &value, 1, 64)?)];
            }
            "--compare" if !demo && !seen.contains("--workers") => {
                for token in value.split(',') {
                    let engine = Engine::Fast(integer(&key, token, 1, 64)?);
                    if engines.contains(&engine) {
                        return Err("duplicate worker count".into());
                    }
                    engines.push(engine);
                }
            }
            "--frames" if demo => count = integer(&key, &value, 2, 10001)?,
            "--duration" if demo => {
                duration = value.parse::<f64>().map_err(|_| "invalid duration")?;
                if !duration.is_finite() || !(1e-6..=100.).contains(&duration) {
                    return Err("duration must be between 0.000001 and 100 seconds".into());
                }
            }
            "--steps" if !demo => steps = integer(&key, &value, 1, 1_000_000)?,
            "--runs" if !demo => runs = integer(&key, &value, 1, 101)?,
            _ => return Err(format!("unknown option for {cmd}: {key}")),
        }
    }
    if engines.iter().any(|e| e.workers() > n) {
        return Err("more workers than rows".into());
    }
    if demo {
        frames::render(scene, engines[0], n, count, duration, &out)
    } else {
        bench::measure(scene, n, steps, runs, &engines)
    }
}
fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("tablewave: {e}\nRun tablewave --help for usage.");
            ExitCode::FAILURE
        }
    }
}
