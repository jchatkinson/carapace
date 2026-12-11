//! Measurement counters for the Newton line search (`perf-counters` feature, native only; off, every
//! hook here is an inlined no-op).
//!
//! `iterate_to_equilibrium` tags each `form_system` call with its purpose, and the global tangent sinks
//! time their scatter (`PatternSink`, `TripletSink`, and the effective-matrix build of
//! `assemble_newmark_system`). A formed tangent that is replaced before it is factored or reused as the
//! next iteration's system is counted as discarded, with its scatter time: what force-only line-search
//! trials could save. Process-wide, so read it from one analysis at a time.

/// Why `iterate_to_equilibrium` formed a system.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Purpose {
    /// The predictor, or the state after a full Newton correction (`eta = 1`).
    Iteration = 0,
    /// A line-search trial step size.
    LineSearchTrial = 1,
    /// The re-evaluation at a step size the line search returned without evaluating it last.
    LineSearchFinal = 2,
}

/// A snapshot of the counters.
#[derive(Debug, Clone, Copy, Default)]
pub struct Counters {
    /// `form_system` calls, indexed by `Purpose`.
    pub calls: [u64; 3],
    /// Wall time inside those calls, ns.
    pub form_ns: [u64; 3],
    /// Of that, global scatter (and effective-matrix combination), ns.
    pub scatter_ns: [u64; 3],
    /// Line searches run (Newton iterations that did not converge at `eta = 1`).
    pub line_searches: u64,
    /// Tangents formed and then thrown away unfactored, and their scatter time, ns.
    pub discarded_tangents: u64,
    pub discarded_scatter_ns: u64,
}

#[cfg(all(feature = "perf-counters", target_arch = "wasm32"))]
compile_error!("the `perf-counters` feature reads `Instant` and is native-only");

#[cfg(feature = "perf-counters")]
mod imp {
    use super::{Counters, Purpose};
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    use std::sync::{Mutex, OnceLock};
    use std::time::Instant;

    static SCATTER_NS: AtomicU64 = AtomicU64::new(0);
    static COUNTERS: Mutex<Counters> = Mutex::new(Counters {
        calls: [0; 3],
        form_ns: [0; 3],
        scatter_ns: [0; 3],
        line_searches: 0,
        discarded_tangents: 0,
        discarded_scatter_ns: 0,
    });

    /// The cost of one `Instant::now()` pair, subtracted from every scatter timing (they are taken per
    /// element, where the timer itself is a visible fraction).
    fn timer_overhead() -> u64 {
        static OVERHEAD: OnceLock<u64> = OnceLock::new();
        *OVERHEAD.get_or_init(|| {
            let start = Instant::now();
            for _ in 0..100_000 {
                std::hint::black_box(Instant::now().elapsed());
            }
            start.elapsed().as_nanos() as u64 / 100_000
        })
    }

    pub struct ScatterTimer(Instant);

    #[inline]
    pub fn scatter_timer() -> ScatterTimer {
        timer_overhead();
        ScatterTimer(Instant::now())
    }

    impl Drop for ScatterTimer {
        fn drop(&mut self) {
            let ns = (self.0.elapsed().as_nanos() as u64).saturating_sub(timer_overhead());
            SCATTER_NS.fetch_add(ns, Relaxed);
        }
    }

    pub fn form<T>(purpose: Purpose, f: impl FnOnce() -> T) -> (T, u64) {
        let scatter0 = SCATTER_NS.load(Relaxed);
        let start = Instant::now();
        let value = f();
        let ns = start.elapsed().as_nanos() as u64;
        let scatter = SCATTER_NS.load(Relaxed) - scatter0;
        let mut c = COUNTERS.lock().expect("perf counters poisoned");
        c.calls[purpose as usize] += 1;
        c.form_ns[purpose as usize] += ns;
        c.scatter_ns[purpose as usize] += scatter;
        (value, scatter)
    }

    pub fn discard(scatter_ns: u64) {
        let mut c = COUNTERS.lock().expect("perf counters poisoned");
        c.discarded_tangents += 1;
        c.discarded_scatter_ns += scatter_ns;
    }

    pub fn line_search() {
        COUNTERS
            .lock()
            .expect("perf counters poisoned")
            .line_searches += 1;
    }

    pub fn snapshot() -> Counters {
        *COUNTERS.lock().expect("perf counters poisoned")
    }

    pub fn reset() {
        *COUNTERS.lock().expect("perf counters poisoned") = Counters::default();
    }
}

#[cfg(not(feature = "perf-counters"))]
mod imp {
    use super::{Counters, Purpose};

    pub struct ScatterTimer;

    #[inline(always)]
    pub fn scatter_timer() -> ScatterTimer {
        ScatterTimer
    }

    #[inline(always)]
    pub fn form<T>(_: Purpose, f: impl FnOnce() -> T) -> (T, u64) {
        (f(), 0)
    }

    #[inline(always)]
    pub fn discard(_: u64) {}

    #[inline(always)]
    pub fn line_search() {}

    /// Always zero without the feature.
    pub fn snapshot() -> Counters {
        Counters::default()
    }

    pub fn reset() {}
}

pub(crate) use imp::{discard, form, line_search, scatter_timer};
pub use imp::{reset, snapshot};
