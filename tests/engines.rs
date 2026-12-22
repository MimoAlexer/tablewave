//! The optimized engine must match the reference on every conserved field
//! and on the adaptive clock, including after a rejected candidate.
use tablewave::{Engine, Grid, Scene, Solver, State};

fn identical(a: &Solver, b: &Solver) {
    assert_eq!(a.grid(), b.grid());
    assert_eq!(a.time().to_bits(), b.time().to_bits());
    assert_eq!(a.last_dt().to_bits(), b.last_dt().to_bits());
    assert_eq!(a.last_courant().to_bits(), b.last_courant().to_bits());
    assert_eq!(a.steps(), b.steps());
    assert_eq!(a.cells().len(), b.cells().len());
    for (i, (p, q)) in a.cells().iter().zip(b.cells()).enumerate() {
        assert_eq!(
            [p.h, p.hu, p.hv].map(f64::to_bits),
            [q.h, q.hu, q.hv].map(f64::to_bits),
            "mismatch at {i}: {p:?} vs {q:?}"
        );
    }
}

#[test]
fn serial_and_scoped_workers_match_at_frame_boundaries() {
    for scene in [Scene::Ripple, Scene::Dam, Scene::Dry] {
        for workers in [1, 2, 3, 5, 9] {
            let mut reference = scene.solver(37, 19).unwrap();
            let mut fast = scene.solver(37, 19).unwrap();
            for t in [0., 0.001, 0.017, 0.017, 0.09, 0.42, 0.61] {
                reference.advance_to(t).unwrap();
                fast.advance_to_with(t, Engine::Fast(workers)).unwrap();
                identical(&reference, &fast);
            }
        }
    }
}

fn mixed(grid: Grid) -> Solver {
    let mut seed = 123456_u64;
    let mut rnd = || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    Solver::new(grid, |_, _| {
        let h = if rnd() < 0.32 {
            0.
        } else {
            0.03 + 0.02 * rnd()
        };
        State::moving(h, 0.6 * rnd() - 0.3, 0.7 * rnd() - 0.35)
    })
    .unwrap()
}

#[test]
fn uneven_bands_single_rows_and_alternating_engines() {
    for (nx, ny, workers) in [
        (1, 1, 1),
        (1, 23, 7),
        (27, 1, 1),
        (3, 5, 5),
        (33, 17, 4),
        (19, 23, 6),
        (65, 32, 3),
    ] {
        let g = Grid::new(nx, ny, 1.25, 0.375).unwrap();
        let (mut a, mut b) = (mixed(g), mixed(g));
        for count in [0, 1, 3, 2, 9, 16, 1, 17] {
            a.advance_steps(count).unwrap();
            b.advance_steps_with(count, Engine::Fast(workers)).unwrap();
            identical(&a, &b);
            a.step(0.003).unwrap();
            b.step(0.003).unwrap();
            identical(&a, &b);
        }
    }
}

#[test]
fn worker_failures_do_not_commit_and_invalid_sizes_do_not_launch() {
    let grid = Grid::new(7, 11, 1., 1.).unwrap();
    for workers in [0, 12, usize::MAX] {
        let mut s = mixed(grid);
        assert!(s.advance_steps_with(4, Engine::Fast(workers)).is_err());
        identical(&s, &mixed(grid));
    }
    for workers in [1, 2, 4, 11] {
        for y_bad in [0., 0.45, 0.95] {
            let bad = || {
                Solver::new(grid, |_, y| {
                    State::still(if y > y_bad && y < y_bad + 0.1 {
                        1e200
                    } else {
                        0.03
                    })
                })
                .unwrap()
            };
            let mut s = bad();
            assert!(s.advance_steps_with(8, Engine::Fast(workers)).is_err());
            identical(&s, &bad());
        }
        let mut s = mixed(grid);
        assert!(s.advance_to_with(f64::NAN, Engine::Fast(workers)).is_err());
        assert!(s.advance_to_with(-1., Engine::Fast(workers)).is_err());
        identical(&s, &mixed(grid));
    }
}

#[test]
fn empty_tray_and_signed_zero_follow_reference() {
    for workers in [1, 3, 7] {
        let g = Grid::new(23, 7, 1., 1.).unwrap();
        let empty = || Solver::new(g, |x, y| State::moving(0., x - 0.5, y - 0.5)).unwrap();
        let (mut a, mut b) = (empty(), empty());
        a.advance_to(2.15).unwrap();
        b.advance_to_with(2.15, Engine::Fast(workers)).unwrap();
        identical(&a, &b);
    }
}

#[test]
fn a_later_rejection_preserves_odd_and_even_committed_buffers() {
    // Deliberately extreme floating-point inputs. The upper wall flux
    // overflows only after one or two successful updates. A lower band
    // may already have written its part of the rejected candidate.
    for (accepted, ny, length, lower, upper, velocity) in [
        (1, 2, 1., 3.5e153, 2.0e153, 9e76),
        (2, 3, 2., 2.8e153, 1.7e153, 1.1e77),
    ] {
        let grid = Grid::new(1, ny, length, ny as f64).unwrap();
        let make = || {
            Solver::new(grid, |_, y| {
                State::moving(
                    if y < (ny - 1) as f64 { lower } else { upper },
                    0.,
                    velocity,
                )
            })
            .unwrap()
        };
        let mut expected = make();
        expected.advance_steps(accepted).unwrap();
        assert_eq!(expected.steps(), accepted as u64);
        for engine in [Engine::Reference, Engine::Fast(1), Engine::Fast(2)] {
            let mut s = make();
            assert!(s.advance_steps_with(accepted + 2, engine).is_err());
            identical(&s, &expected);
            assert!(s.advance_steps_with(1, engine).is_err());
            identical(&s, &expected);
        }
    }
}
