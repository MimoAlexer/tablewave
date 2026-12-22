use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

fn cli(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_tablewave"))
        .args(args)
        .output()
        .unwrap()
}

struct Temp(PathBuf);
impl Temp {
    fn new() -> Self {
        let id = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let p = std::env::temp_dir().join(format!("tablewave-{}-{id}", std::process::id()));
        fs::create_dir(&p).unwrap();
        Self(p)
    }
}
impl Drop for Temp {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn demo_is_portable_reproducible_and_does_not_overwrite() {
    let tmp = Temp::new();
    let (a, b) = (tmp.0.join("first"), tmp.0.join("second"));
    let render = |p: &std::path::Path| {
        cli(&[
            "demo",
            "ripple",
            "--size",
            "17",
            "--frames",
            "4",
            "--duration",
            "0.15",
            "--out",
            p.to_str().unwrap(),
        ])
    };
    for p in [&a, &b] {
        let run = render(p);
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        assert_eq!(fs::read_dir(p).unwrap().count(), 6);
    }
    assert!(!render(&a).status.success());
    for f in fs::read_dir(&a).unwrap() {
        let name = f.unwrap().file_name();
        assert_eq!(
            fs::read(a.join(&name)).unwrap(),
            fs::read(b.join(&name)).unwrap()
        );
    }
    let ppm = fs::read(a.join("frame-00003.ppm")).unwrap();
    let header = b"P6\n17 17\n255\n";
    assert!(ppm.starts_with(header));
    assert_eq!(ppm.len(), header.len() + 17 * 17 * 3);
    assert_ne!(ppm, fs::read(a.join("frame-00000.ppm")).unwrap());
    let summary = fs::read_to_string(a.join("summary.csv")).unwrap();
    assert_eq!(summary.lines().count(), 5);
    assert!(summary.lines().last().unwrap().starts_with("3,0.15,"));
    let cut = fs::read_to_string(a.join("centerline.csv")).unwrap();
    assert_eq!(cut.lines().count(), 1 + 4 * 17);
}
#[test]
fn benchmark_is_machine_readable_and_repeats_state() {
    let output = cli(&[
        "bench", "dam", "--size", "14", "--steps", "8", "--runs", "3",
    ]);
    assert!(output.status.success());
    let csv = String::from_utf8(output.stdout).unwrap();
    let mut lines = csv.lines();
    assert!(lines
        .next()
        .unwrap()
        .starts_with("scene,n,engine,workers,steps,trial,elapsed_ns"));
    let mut keys = Vec::new();
    for l in lines {
        let cols: Vec<_> = l.split(',').collect();
        assert_eq!(cols.len(), 12);
        assert_eq!(&cols[..5], ["dam", "14", "reference", "1", "8"]);
        assert!(cols[6].parse::<u128>().unwrap() > 0);
        assert!(cols[7].parse::<f64>().unwrap() > 0.);
        assert!(cols[9].parse::<f64>().unwrap().abs() < 5e-14);
        keys.push(cols[11]);
    }
    assert_eq!(keys.len(), 3);
    assert!(keys.iter().all(|k| *k == keys[0]));
}
#[test]
fn command_line_rejects_mistakes() {
    for args in [
        &["demo", "unknown"][..],
        &["demo", "dam", "--frames", "1"],
        &["demo", "dam", "--duration", "NaN"],
        &["bench", "dry", "--steps", "0"],
        &["bench", "dry", "--size", "4", "--size", "8"],
        &["bench", "ripple", "--out", "bad"],
        &["demo", "dam", "--size", "99999999999"],
        &["demo", "dry", "--size"],
        &["demo", "dam", "--out", "--frames"],
        &["bench", "dry", "--workers", "0"],
        &["bench", "dam", "--size", "3", "--workers", "4"],
        &["bench", "dam", "--compare", "1,1"],
        &["bench", "dam", "--workers", "2", "--compare", "1,2"],
    ] {
        let output = cli(args);
        assert!(
            !output.status.success()
                && String::from_utf8_lossy(&output.stderr).contains("tablewave:")
        );
    }
}

#[test]
fn parallel_demo_matches_reference_including_csv() {
    let dir = Temp::new();
    let refpath = dir.0.join("reference");
    let fastpath = dir.0.join("fast");
    for (path, extra) in [(&refpath, vec![]), (&fastpath, vec!["--workers", "3"])] {
        let mut args = vec![
            "demo",
            "dry",
            "--size",
            "31",
            "--duration",
            "0.375",
            "--frames",
            "13",
            "--out",
            path.to_str().unwrap(),
        ];
        args.extend(extra);
        let out = cli(&args);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
    for item in fs::read_dir(&refpath).unwrap() {
        let name = item.unwrap().file_name();
        assert_eq!(
            fs::read(refpath.join(&name)).unwrap(),
            fs::read(fastpath.join(&name)).unwrap()
        );
    }
}

#[test]
fn compare_rotates_and_checks_every_worker_count() {
    let out = cli(&[
        "bench",
        "ripple",
        "--size",
        "25",
        "--steps",
        "12",
        "--runs",
        "3",
        "--compare",
        "1,3",
    ]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let csv = String::from_utf8(out.stdout).unwrap();
    let rows: Vec<_> = csv
        .lines()
        .skip(1)
        .map(|l| l.split(',').collect::<Vec<_>>())
        .collect();
    assert_eq!(rows.len(), 9);
    for (i, r) in rows.iter().enumerate() {
        let (e, w) = [("reference", "1"), ("fast", "1"), ("fast", "3")][(i % 3 + i / 3) % 3];
        assert_eq!((r[2], r[3]), (e, w));
        assert_eq!(r[5], (1 + i / 3).to_string());
        assert_eq!(&r[8..], &rows[0][8..]);
    }
}

#[test]
fn output_hides_unavailable_exact_comparisons() {
    let tmp = Temp::new();
    // At 0.2 s both gate solutions are valid. At 0.4 s only the wet gate
    // solution remains valid. At 0.6 s the wet fan has also touched a wall.
    const N: usize = 19;
    for (scene, valid_frames) in [("ripple", 0), ("dam", 3), ("dry", 2)] {
        let path = tmp.0.join(scene);
        let out = cli(&[
            "demo",
            scene,
            "--size",
            "19",
            "--duration",
            "0.6",
            "--frames",
            "4",
            "--out",
            path.to_str().unwrap(),
        ]);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let summary = fs::read_to_string(path.join("summary.csv")).unwrap();
        let cut = fs::read_to_string(path.join("centerline.csv")).unwrap();
        let mut rows = summary.lines();
        let mut profiles = cut.lines();
        let headings: Vec<_> = rows.next().unwrap().split(',').collect();
        let column = |name: &str| headings.iter().position(|&h| h == name).unwrap();
        let h_err = column("relative_l1_h");
        let q_err = column("relative_l1_hu");
        let front = column("exact_front_x_m");
        assert!(profiles
            .next()
            .unwrap()
            .ends_with(",exact_h_m,exact_hu_m2_s"));
        for i in 0..4 {
            let row: Vec<_> = rows.next().unwrap().split(',').collect();
            assert_eq!(row.len(), headings.len());
            let valid = i < valid_frames;
            assert_eq!(!row[h_err].is_empty(), valid);
            assert_eq!(!row[front].is_empty(), valid);
            // At t=0 the exact discharge is identically zero, so the
            // relative discharge error has no denominator.
            assert_eq!(!row[q_err].is_empty(), valid && i > 0);
            if valid {
                let error = row[h_err].parse::<f64>().unwrap();
                assert!(error.is_finite() && error >= 0.);
                let x = row[front].parse::<f64>().unwrap();
                assert!((0.5..=1.).contains(&x));
                if i == 0 {
                    assert_eq!(x, 0.5);
                    assert!(error < 1e-14);
                } else {
                    assert!(row[q_err].parse::<f64>().unwrap().is_finite());
                }
            }
            for _ in 0..N {
                let fields: Vec<_> = profiles.next().unwrap().split(',').collect();
                assert_eq!(fields.len(), 9);
                assert_eq!(fields[0].parse::<usize>().unwrap(), i);
                for field in &fields[7..] {
                    if valid {
                        assert!(field.parse::<f64>().unwrap().is_finite());
                    } else {
                        assert!(field.is_empty());
                    }
                }
            }
        }
        assert!(rows.next().is_none());
        assert!(profiles.next().is_none());
    }
}

#[cfg(target_os = "linux")]
#[test]
fn a_failed_csv_write_reports_an_error_instead_of_panicking() {
    // /dev/full reliably returns ENOSPC on a write, including a buffered flush.
    let sink = fs::OpenOptions::new()
        .write(true)
        .open("/dev/full")
        .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_tablewave"))
        .args(["bench", "dam", "--size", "8", "--steps", "2", "--runs", "1"])
        .stdout(sink)
        .output()
        .unwrap();
    let message = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "{message}");
    assert!(message.contains("tablewave:"), "{message}");
    assert!(!message.contains("panicked"), "{message}");
}
