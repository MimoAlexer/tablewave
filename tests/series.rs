//! A saved frame must refer to a committed state, including when a consumer
//! stops the sequence early or a step is rejected.
use tablewave::{Diagnostics, Engine, Frame, Grid, Scene, Solver, State};

fn fields(q: &State) -> [u64; 3] {
    [q.h, q.hu, q.hv].map(f64::to_bits)
}

fn same_diagnostics(a: Diagnostics, b: Diagnostics) {
    let bits = |d: Diagnostics| {
        [
            d.volume,
            d.energy,
            d.kinetic,
            d.available,
            d.momentum.0,
            d.momentum.1,
            d.min_depth,
            d.max_depth,
            d.max_speed,
        ]
        .map(f64::to_bits)
    };
    assert_eq!(bits(a), bits(b));
    assert_eq!(a.dry_cells, b.dry_cells);
}

fn check_frame(frame: &Frame<'_>, expected: &Solver) {
    assert_eq!(frame.grid, expected.grid());
    assert_eq!(frame.time.to_bits(), expected.time().to_bits());
    assert_eq!(frame.last_dt.to_bits(), expected.last_dt().to_bits());
    assert_eq!(
        frame.last_courant.to_bits(),
        expected.last_courant().to_bits()
    );
    assert_eq!(frame.steps, expected.steps());
    assert_eq!(frame.rows().len(), frame.grid.ny());
    for (&a, b) in frame
        .rows()
        .iter()
        .zip(expected.cells().chunks_exact(frame.grid.nx()))
    {
        assert!(a.iter().map(fields).eq(b.iter().map(fields)));
    }
    same_diagnostics(frame.diagnostics(), expected.diagnostics());
}

fn check_solver(s: &Solver, expected: &Solver) {
    assert_eq!(s.time().to_bits(), expected.time().to_bits());
    assert_eq!(s.last_dt().to_bits(), expected.last_dt().to_bits());
    assert_eq!(
        s.last_courant().to_bits(),
        expected.last_courant().to_bits()
    );
    assert_eq!(s.steps(), expected.steps());
    assert!(s
        .cells()
        .iter()
        .map(fields)
        .eq(expected.cells().iter().map(fields)));
}

#[test]
fn frame_sequence_reuses_workers_and_matches_direct_steps() {
    let times = [
        0.013, 0.013, 0.014, 0.025, 0.025, 0.063, 0.12, 0.42, 0.73, 0.73,
    ];
    for scene in [Scene::Ripple, Scene::Dam, Scene::Dry] {
        for engine in [
            Engine::Reference,
            Engine::Fast(1),
            Engine::Fast(2),
            Engine::Fast(5),
            Engine::Fast(11),
        ] {
            let mut expected = scene.solver(37, 11).unwrap();
            let mut s = scene.solver(37, 11).unwrap();
            expected.advance_to(times[0]).unwrap();
            s.advance_to(times[0]).unwrap();
            let mut seen = 0;
            s.visit_times(&times, engine, |id, frame| {
                assert_eq!(id, seen);
                expected.advance_to(times[id])?;
                check_frame(frame, &expected);
                seen += 1;
                Ok(())
            })
            .unwrap();
            assert_eq!(seen, times.len());
            check_solver(&s, &expected);
            expected.advance_steps(3).unwrap();
            s.advance_steps_with(3, engine).unwrap();
            check_solver(&s, &expected);
        }
    }
}

#[test]
fn schedule_validation_precedes_all_callbacks_and_steps() {
    let mut s = Scene::Dry.solver(19, 7).unwrap();
    s.advance_to(0.01).unwrap();
    let mut expected = Scene::Dry.solver(19, 7).unwrap();
    expected.advance_to(0.01).unwrap();
    for times in [
        [0.02, 0.03, 0.029],
        [0.02, 0.03, f64::NAN],
        [0.001, 0.013, 0.02],
    ] {
        for engine in [Engine::Reference, Engine::Fast(1), Engine::Fast(3)] {
            assert!(s
                .visit_times(&times, engine, |_, _| panic!(
                    "invalid schedule was accepted"
                ))
                .is_err());
            check_solver(&s, &expected);
        }
    }
    for workers in [0, 8, usize::MAX] {
        assert!(s
            .visit_times(&[0.01, 0.02], Engine::Fast(workers), |_, _| panic!(
                "invalid workers were accepted"
            ))
            .is_err());
    }
    s.visit_times(&[], Engine::Fast(3), |_, _| panic!("empty schedule"))
        .unwrap();
    check_solver(&s, &expected);
}

#[test]
fn failed_visitors_leave_a_resumable_committed_state() {
    let times = [0., 0.0001, 0.0002, 0.0003];
    for engine in [Engine::Reference, Engine::Fast(1), Engine::Fast(4)] {
        for stop in 0..times.len() {
            let mut s = Scene::Dam.solver(31, 15).unwrap();
            let mut expected = Scene::Dam.solver(31, 15).unwrap();
            let err = s
                .visit_times(&times, engine, |i, f| {
                    expected.advance_to(times[i])?;
                    check_frame(f, &expected);
                    if i == stop {
                        Err("stop".to_string())
                    } else {
                        Ok(())
                    }
                })
                .unwrap_err();
            assert_eq!(err, "stop");
            assert_eq!(s.steps(), stop as u64);
            check_solver(&s, &expected);
            s.advance_to_with(0.2, engine).unwrap();
            expected.advance_to(0.2).unwrap();
            check_solver(&s, &expected);
        }
    }
}

#[test]
fn a_failed_candidate_is_never_observed() {
    let g = Grid::new(3, 9, 1., 1.).unwrap();
    let make = || Solver::new(g, |_, y| State::still(if y > 0.8 { 1e200 } else { 0.03 })).unwrap();
    let mut s = make();
    let mut seen = 0;
    let error = s
        .visit_times(&[0., 0.1, 0.2], Engine::Fast(3), |i, _| {
            assert_eq!(i, 0);
            seen += 1;
            Ok(())
        })
        .unwrap_err();
    assert!(error.contains("invalid state"));
    assert_eq!(seen, 1);
    check_solver(&s, &make());
}

#[cfg(panic = "unwind")]
#[test]
fn unwinding_a_visitor_keeps_the_right_buffer() {
    use std::panic::{catch_unwind, AssertUnwindSafe};
    let mut s = Scene::Ripple.solver(17, 9).unwrap();
    let mut expected = Scene::Ripple.solver(17, 9).unwrap();
    expected.advance_to(0.001).unwrap();
    let panic = catch_unwind(AssertUnwindSafe(|| {
        s.visit_times(&[0.001, 0.002], Engine::Fast(3), |_, _| {
            panic!("test visitor unwind")
        })
        .unwrap();
    }));
    assert!(panic.is_err());
    check_solver(&s, &expected);
    s.advance_to_with(0.4, Engine::Fast(3)).unwrap();
    expected.advance_to(0.4).unwrap();
    check_solver(&s, &expected);
}
