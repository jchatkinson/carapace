//! Convergence diagnostics (`docs/plans/convergence-diagnostics.md`): what a Newton attempt did, iteration by
//! iteration, and a verdict on why a failed one failed. `Normal` keeps only values the loop computes anyway (plus
//! one residual norm per iteration); `High` adds the equations and elements that moved most and the time split.

use nalgebra::DVector;

use super::Algorithm;

/// How much a run records about convergence (`header.diagnostics`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DiagnosticsLevel {
    #[default]
    Normal,
    High,
}

/// Seconds on a monotonic clock, supplied by the host (`Instant` natively, `performance.now` in a browser): `core`
/// reads no clock of its own, so it runs the same everywhere. Without one every duration is zero.
pub type Clock = fn() -> f64;

/// What a transient analysis records, and with which clock.
#[derive(Debug, Clone, Copy, Default)]
pub struct Diagnostics {
    pub level: DiagnosticsLevel,
    pub clock: Option<Clock>,
}

impl Diagnostics {
    pub fn now(&self) -> f64 {
        self.clock.map_or(0.0, |clock| clock())
    }

    pub fn high(&self) -> bool {
        self.level == DiagnosticsLevel::High
    }
}

/// One Newton iteration: the norm of the correction the test saw, the residual norm at the accepted state (NaN
/// when a displacement test passed before reassembly), the line-search factor (1 without one) and whether the
/// tangent was factored for it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IterationRecord {
    pub du: f64,
    pub residual: f64,
    pub eta: f64,
    pub factored: bool,
}

/// Why a failed attempt failed, read from its iteration record (`classify`). A diagnosis aid: the solver never acts
/// on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum Verdict {
    /// The corrections grow (or went non-finite), or an element could not determine its state: a smaller step, or a mechanism or missing mass.
    Diverging = 1,
    /// The corrections go up and down: often a material flipping between branches; a line search or another
    /// algorithm helps.
    Oscillating = 2,
    /// The corrections stay about the same size: a stale tangent; Newton instead of a reused one.
    Stalling = 3,
    /// The corrections fall steadily but ran out of iterations: more iterations.
    Slow = 4,
    /// The tangent would not factor, or solved to non-finite values: constraints, released DOFs, a massless
    /// mechanism.
    Singular = 5,
}

impl Verdict {
    pub fn code(self) -> u8 {
        self as u8
    }

    pub fn from_code(code: u8) -> Option<Self> {
        Some(match code {
            1 => Verdict::Diverging,
            2 => Verdict::Oscillating,
            3 => Verdict::Stalling,
            4 => Verdict::Slow,
            5 => Verdict::Singular,
            _ => return None,
        })
    }

    pub fn name(self) -> &'static str {
        match self {
            Verdict::Diverging => "diverging",
            Verdict::Oscillating => "oscillating",
            Verdict::Stalling => "stalling",
            Verdict::Slow => "slow",
            Verdict::Singular => "singular",
        }
    }
}

/// The geometric mean of the last (up to three) ratios of successive correction norms: the convergence rate, below
/// 1 when the corrections shrink.
pub fn convergence_rate(records: &[IterationRecord]) -> Option<f64> {
    let du: Vec<f64> = records.iter().map(|r| r.du).collect();
    let ratios: Vec<f64> = du
        .windows(2)
        .filter(|w| w[0] > 0.0 && w[1].is_finite() && w[0].is_finite())
        .map(|w| w[1] / w[0])
        .collect();
    let last = &ratios[ratios.len().saturating_sub(3)..];
    if last.is_empty() || last.iter().any(|r| *r <= 0.0) {
        return None;
    }
    Some((last.iter().map(|r| r.ln()).sum::<f64>() / last.len() as f64).exp())
}

/// Classifies a failed attempt from its iteration record. `singular` when the tangent failed to factor or solved to
/// non-finite values. Thresholds: a rate above 1.2 diverges, alternating differences over the last three iterations (or
/// a period-two pattern) oscillate, a rate within 0.8–1.2 stalls, anything that still decreased is slow.
pub fn classify(records: &[IterationRecord], singular: bool) -> Verdict {
    if singular {
        return Verdict::Singular;
    }
    if records
        .iter()
        .any(|r| !r.du.is_finite() || r.residual.is_infinite())
    {
        return Verdict::Diverging;
    }
    let du: Vec<f64> = records.iter().map(|r| r.du).collect();
    let n = du.len();
    if n < 2 {
        return Verdict::Slow;
    }
    if du[n - 1] > 10.0 * du[0] && du[0] > 0.0 {
        return Verdict::Diverging;
    }
    if n >= 4 {
        let diffs: Vec<f64> = du.windows(2).map(|w| w[1] - w[0]).collect();
        let last = &diffs[diffs.len() - 3..];
        let alternating = last.windows(2).all(|w| w[0] * w[1] < 0.0);
        let significant = last
            .iter()
            .zip(&du[n - 4..n - 1])
            .all(|(d, x)| d.abs() > 0.05 * x.abs());
        if alternating && significant {
            return Verdict::Oscillating;
        }
        // Period two: every other value repeats while neighbours differ.
        let (a, b, c, d) = (du[n - 4], du[n - 3], du[n - 2], du[n - 1]);
        let close = |x: f64, y: f64| (x - y).abs() <= 0.1 * x.abs().max(y.abs());
        if close(a, c) && close(b, d) && !close(c, d) {
            return Verdict::Oscillating;
        }
    }
    match convergence_rate(records) {
        Some(rate) if rate > 1.2 => Verdict::Diverging,
        Some(rate) if rate >= 0.8 => Verdict::Stalling,
        Some(_) => Verdict::Slow,
        None => Verdict::Stalling,
    }
}

/// An equation that moved most on a failed attempt's last iterations (`High`): its largest correction and its
/// largest residual scaled by the test's force tolerance (unscaled when the test has none).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HotEquation {
    pub equation: usize,
    pub du: f64,
    pub residual: f64,
}

/// A coarse state of an element's materials (`ElementOps::probe`), from the tangent against the initial one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
#[repr(u8)]
pub enum Regime {
    /// Tangent within 5% of the initial one (elastic, or unloading along it).
    Elastic = 0,
    /// Tangent between 5% and 95% of the initial one.
    Hardening = 1,
    /// Tangent within 5% of zero: yielded on a flat branch or at a cap.
    Flat = 2,
    /// Negative tangent.
    Softening = 3,
}

impl Regime {
    pub fn of_ratio(ratio: f64) -> Self {
        if !ratio.is_finite() || ratio >= 0.95 {
            Regime::Elastic
        } else if ratio < -0.05 {
            Regime::Softening
        } else if ratio.abs() <= 0.05 {
            Regime::Flat
        } else {
            Regime::Hardening
        }
    }

    pub fn from_code(code: u8) -> Self {
        match code {
            1 => Regime::Hardening,
            2 => Regime::Flat,
            3 => Regime::Softening,
            _ => Regime::Elastic,
        }
    }
}

/// An element's nonlinear state at the trial displacements: the smallest tangent ratio (current over initial) over
/// its materials or fibers, and the regime of that ratio.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElementProbe {
    pub tangent_ratio: f64,
    pub regime: Regime,
}

impl ElementProbe {
    /// The probe of the smallest of `ratios` (`None` when there are none, e.g. only materials with no initial
    /// stiffness).
    pub fn of_ratios(ratios: impl IntoIterator<Item = f64>) -> Option<Self> {
        let ratio = ratios
            .into_iter()
            .filter(|r| r.is_finite())
            .fold(None, |acc: Option<f64>, r| {
                Some(acc.map_or(r, |a| a.min(r)))
            })?;
        Some(ElementProbe {
            tangent_ratio: ratio,
            regime: Regime::of_ratio(ratio),
        })
    }

    /// The ratio of one material: its trial tangent over its initial one (`None` without initial stiffness).
    pub fn ratio(tangent: f64, initial: f64) -> Option<f64> {
        (initial.is_finite() && initial.abs() > 0.0).then(|| tangent / initial)
    }
}

/// An element blamed for a failed attempt (`High`): how often its regime flipped back and forth within the attempt,
/// how many of the attempt's hot equations it touches, and its state at the end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElementBlame<EId> {
    pub element: EId,
    pub flips: u32,
    pub hot: u32,
    pub tangent_ratio: f64,
    pub regime: Regime,
}

/// Seconds an attempt spent in assembly, factorization, solves and commit (`High`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct CostSplit {
    pub assembly: f64,
    pub factorization: f64,
    pub solve: f64,
    pub commit: f64,
}

impl CostSplit {
    pub fn add(&mut self, other: &CostSplit) {
        self.assembly += other.assembly;
        self.factorization += other.factorization;
        self.solve += other.solve;
        self.commit += other.commit;
    }
}

/// One attempt at a step or a piece of it. Converged attempts carry no iteration record (only their cost); failed
/// ones carry the record and a verdict, and at `High` the hot equations, blamed elements and time split.
#[derive(Debug, Clone)]
pub struct AttemptReport<EId> {
    /// The step (1-based, over the analysis).
    pub step: usize,
    /// Attempts made at this step before this one.
    pub index: u32,
    /// The piece size: `dt / 2^halvings` (0 for the whole step).
    pub halvings: u32,
    /// The attempt's place in its ladder: 0 for the stage's own algorithm, `k` for the `k`-th fallback.
    pub rung: u32,
    pub algorithm: Algorithm,
    pub max_iter: usize,
    pub iterations: usize,
    pub converged: bool,
    pub verdict: Option<Verdict>,
    pub record: Vec<IterationRecord>,
    pub seconds: f64,
    pub hot: Vec<HotEquation>,
    pub blame: Vec<ElementBlame<EId>>,
    pub cost: Option<CostSplit>,
}

/// Hot equations kept per failed attempt.
pub const HOT_EQUATIONS: usize = 20;
/// Blamed elements kept per failed attempt.
pub const BLAMED_ELEMENTS: usize = 20;

/// The iteration loop's notebook for one attempt (`iterate_to_equilibrium`). Reused across attempts: `clear`
/// keeps its capacity, so a step allocates nothing for it.
#[derive(Debug, Default)]
pub(crate) struct IterationLog<EId> {
    pub(crate) records: Vec<IterationRecord>,
    pub(crate) singular: bool,
    pub(crate) diagnostics: Diagnostics,
    /// `High` only: the last two iterations' corrections and residuals (residuals scaled when the test has a force
    /// tolerance), newest last.
    pub(crate) last: Vec<(DVector<f64>, DVector<f64>)>,
    /// `High` only: the probed elements and their previous regime and flip counts.
    pub(crate) probes: Vec<ProbeTrack<EId>>,
    pub(crate) cost: CostSplit,
}

#[derive(Debug, Clone)]
pub(crate) struct ProbeTrack<EId> {
    pub(crate) element: EId,
    pub(crate) history: [Option<Regime>; 2],
    pub(crate) flips: u32,
    pub(crate) last: Option<ElementProbe>,
}

impl<EId: Copy> IterationLog<EId> {
    pub(crate) fn new(diagnostics: Diagnostics) -> Self {
        IterationLog {
            records: Vec::new(),
            singular: false,
            diagnostics,
            last: Vec::new(),
            probes: Vec::new(),
            cost: CostSplit::default(),
        }
    }

    pub(crate) fn clear(&mut self) {
        self.records.clear();
        self.singular = false;
        self.last.clear();
        self.cost = CostSplit::default();
        for p in &mut self.probes {
            p.history = [None, None];
            p.flips = 0;
            p.last = None;
        }
    }

    pub(crate) fn high(&self) -> bool {
        self.diagnostics.high()
    }

    /// Keeps this iteration's correction and (scaled) residual, `High` only.
    pub(crate) fn keep_vectors(&mut self, du: &DVector<f64>, residual: &DVector<f64>) {
        if self.last.len() == 2 {
            self.last.remove(0);
        }
        self.last.push((du.clone(), residual.clone()));
    }

    /// Feeds one iteration's element probes (in `probes` order), counting a flip when an element returns to the regime
    /// it had two iterations ago after leaving it.
    pub(crate) fn observe_probes(&mut self, probes: &[Option<ElementProbe>]) {
        for (track, probe) in self.probes.iter_mut().zip(probes) {
            let regime = probe.map(|p| p.regime);
            if let (Some(now), [Some(before), Some(middle)]) = (regime, track.history) {
                if now == before && middle != now {
                    track.flips += 1;
                }
            }
            track.history = [track.history[1], regime];
            track.last = *probe;
        }
    }

    /// The top equations by correction and by residual over the kept iterations, merged.
    pub(crate) fn hot_equations(&self) -> Vec<HotEquation> {
        let mut best: std::collections::HashMap<usize, HotEquation> = Default::default();
        for (du, residual) in &self.last {
            for v in [du, residual] {
                for eq in top_indices(v, HOT_EQUATIONS) {
                    let e = best.entry(eq).or_insert(HotEquation {
                        equation: eq,
                        du: 0.0,
                        residual: 0.0,
                    });
                    e.du = e.du.max(du[eq].abs());
                    e.residual = e.residual.max(residual[eq].abs());
                }
            }
        }
        let mut hot: Vec<HotEquation> = best.into_values().collect();
        // Rank by the larger of the two normalized by their maxima, so both lists contribute.
        let du_max = hot
            .iter()
            .map(|h| h.du)
            .fold(0.0, f64::max)
            .max(f64::MIN_POSITIVE);
        let r_max = hot
            .iter()
            .map(|h| h.residual)
            .fold(0.0, f64::max)
            .max(f64::MIN_POSITIVE);
        let score = |h: &HotEquation| (h.du / du_max).max(h.residual / r_max);
        hot.sort_by(|a, b| {
            score(b)
                .total_cmp(&score(a))
                .then(a.equation.cmp(&b.equation))
        });
        hot.truncate(HOT_EQUATIONS);
        hot
    }
}

/// Indices of the `k` largest `|v_i|` (finite only), unordered.
fn top_indices(v: &DVector<f64>, k: usize) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..v.len()).filter(|&i| v[i].is_finite()).collect();
    if idx.len() > k {
        idx.select_nth_unstable_by(k - 1, |&a, &b| v[b].abs().total_cmp(&v[a].abs()));
        idx.truncate(k);
    }
    idx
}

/// Cost of one algorithm over a stage: attempts, those that converged, and seconds in each kind.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct AlgorithmCost {
    pub attempts: u32,
    pub converged: u32,
    pub seconds_converged: f64,
    pub seconds_failed: f64,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(du: &[f64]) -> Vec<IterationRecord> {
        du.iter()
            .map(|&du| IterationRecord {
                du,
                residual: f64::NAN,
                eta: 1.0,
                factored: true,
            })
            .collect()
    }

    #[test]
    fn verdicts_on_synthetic_sequences() {
        assert_eq!(
            classify(&rec(&[1.0, 2.0, 4.0, 9.0]), false),
            Verdict::Diverging
        );
        assert_eq!(
            classify(&rec(&[1.0, 0.5, 0.3, 50.0]), false),
            Verdict::Diverging
        );
        assert_eq!(classify(&rec(&[1.0, f64::NAN]), false), Verdict::Diverging);
        assert_eq!(
            classify(&rec(&[1.0, 0.5, 1.0, 0.5, 1.0]), false),
            Verdict::Oscillating
        );
        assert_eq!(
            classify(&rec(&[1.0, 0.3, 0.6, 0.31, 0.59]), false),
            Verdict::Oscillating
        );
        assert_eq!(
            classify(&rec(&[1.0, 0.98, 0.97, 0.96]), false),
            Verdict::Stalling
        );
        assert_eq!(
            classify(&rec(&[1.0, 0.5, 0.25, 0.12]), false),
            Verdict::Slow
        );
        assert_eq!(classify(&rec(&[1.0, 0.5]), true), Verdict::Singular);
        assert_eq!(classify(&rec(&[1.0]), false), Verdict::Slow);
    }

    #[test]
    fn borderline_verdicts() {
        // A rate of exactly 0.8 stalls; just below is slow. A small wobble on a falling sequence is not oscillation.
        assert_eq!(classify(&rec(&[1.0, 0.85, 0.72]), false), Verdict::Stalling);
        assert_eq!(classify(&rec(&[1.0, 0.75, 0.56]), false), Verdict::Slow);
        assert_eq!(
            classify(&rec(&[1.0, 0.5, 0.51, 0.25, 0.252]), false),
            Verdict::Slow
        );
        assert_eq!(classify(&rec(&[1.0, 1.1, 1.2]), false), Verdict::Stalling);
        assert_eq!(classify(&rec(&[1.0, 1.3, 1.7]), false), Verdict::Diverging);
    }

    #[test]
    fn rate_is_the_geometric_mean_of_the_last_ratios() {
        let rate = convergence_rate(&rec(&[8.0, 4.0, 2.0, 1.0])).unwrap();
        assert!((rate - 0.5).abs() < 1e-12);
    }

    #[test]
    fn flips_count_returns_to_an_earlier_regime() {
        let mut log = IterationLog::<u32>::new(Diagnostics::default());
        log.probes.push(ProbeTrack {
            element: 7,
            history: [None, None],
            flips: 0,
            last: None,
        });
        let p = |regime| {
            Some(ElementProbe {
                tangent_ratio: 0.0,
                regime,
            })
        };
        for r in [
            Regime::Elastic,
            Regime::Flat,
            Regime::Elastic,
            Regime::Flat,
            Regime::Flat,
        ] {
            log.observe_probes(&[p(r)]);
        }
        assert_eq!(log.probes[0].flips, 2);
    }

    #[test]
    fn hot_equations_rank_by_correction_and_residual() {
        let mut log = IterationLog::<u32>::new(Diagnostics {
            level: DiagnosticsLevel::High,
            clock: None,
        });
        let du = DVector::from_column_slice(&[0.0, 5.0, 0.1, 0.0]);
        let r = DVector::from_column_slice(&[0.0, 0.0, 0.0, 9.0]);
        log.keep_vectors(&du, &r);
        let hot = log.hot_equations();
        let eqs: Vec<usize> = hot.iter().take(2).map(|h| h.equation).collect();
        assert!(eqs.contains(&1) && eqs.contains(&3), "{hot:?}");
    }
}
