/// Post-processes a raw Newton correction to actually reduce the residual,
/// rather than accepting it outright. Closed enum. Follows OpenSees'
/// `BisectionLineSearch`/`RegulaFalsiLineSearch` (and Xara's port in
/// `SRC/analysis/algorithm/equiSolnAlgo/search/`, which uses one sign for
/// every `s`), see `docs/algorithms.md`: on the 1-D "energy"
/// `s(eta) = du . residual(eta)`, skip the search when `|s(1)/s(0)| <= tol`,
/// otherwise bracket a sign change by growing `eta` fourfold, then refine
/// by bisection or false position (`RegulaFalsi`) until `|s(eta)/s(0)| <= tol`.
/// `tol` is that ratio (OpenSees' default 0.8), not an absolute `s`.
/// Only these two for now — `Secant`/`InitialInterpolatedLineSearch` can
/// diverge without a bracket and aren't needed until a specific model
/// demands them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LineSearch {
    Bisection {
        tol: f64,
        max_iter: usize,
        max_eta: f64,
    },
    RegulaFalsi {
        tol: f64,
        max_iter: usize,
        max_eta: f64,
    },
}

/// `RegulaFalsi`'s lower bound on a trial `eta`: OpenSees' default `minEta`, which the wire format does not expose.
const MIN_ETA: f64 = 0.1;

impl LineSearch {
    fn params(&self) -> (f64, usize, f64) {
        match *self {
            LineSearch::Bisection {
                tol,
                max_iter,
                max_eta,
            }
            | LineSearch::RegulaFalsi {
                tol,
                max_iter,
                max_eta,
            } => (tol, max_iter, max_eta),
        }
    }

    /// Given `s0 = du . residual` at `eta = 0` and `s1` at `eta = 1` (the raw
    /// correction, already applied), and `eval` to move the state to another
    /// `eta` and return `s` there, returns the accepted `eta`: always the last
    /// one evaluated, or `1.0` (no search, or no bracket found, as in OpenSees).
    /// Step by step as OpenSees' `search`:
    /// 1. No search when `|s1/s0| <= tol` (or `s1 == s0`).
    /// 2. Bracket: while `s(eta_u)` has the sign of `s0` and `eta_u < max_eta`,
    ///    `eta_u *= 4` (the lower end stays at 0); accept `eta_u` at once if
    ///    `|s/s0| < tol` there. No bracket: back to `eta = 1`.
    /// 3. Refine while `|s/s0| > tol`, at most `max_iter` times: the midpoint,
    ///    or the false-position root clamped to `max_eta`, reset to 1 when the
    ///    ratio grew past the initial one, and kept above `MIN_ETA`.
    pub(crate) fn resolve(&self, s0: f64, s1: f64, mut eval: impl FnMut(f64) -> f64) -> f64 {
        let (tol, max_iter, max_eta) = self.params();
        let r0 = if s0 != 0.0 { (s1 / s0).abs() } else { 0.0 };
        if r0 <= tol || s1 == s0 {
            return 1.0;
        }
        let (mut eta_l, mut s_l) = (0.0, s0);
        let (mut eta_u, mut s_u) = (1.0, s1);
        let mut r = r0;
        while s_u * s_l > 0.0 && eta_u < max_eta {
            eta_u *= 4.0;
            s_u = eval(eta_u);
            r = (s_u / s0).abs();
            if r < tol {
                return eta_u;
            }
        }
        if s_u * s_l > 0.0 {
            return 1.0;
        }

        let mut eta = eta_u;
        for _ in 0..max_iter {
            if r <= tol {
                break;
            }
            let next = match self {
                LineSearch::Bisection { .. } => 0.5 * (eta_u + eta_l),
                LineSearch::RegulaFalsi { .. } => {
                    let mut next = eta_u - s_u * (eta_l - eta_u) / (s_l - s_u);
                    if next > max_eta {
                        next = max_eta;
                    }
                    if r > r0 {
                        next = 1.0;
                    }
                    next.max(MIN_ETA)
                }
            };
            if next == eta {
                break;
            }
            eta = next;
            let s = eval(eta);
            r = (s / s0).abs();
            if s * s_u < 0.0 {
                (eta_l, s_l) = (eta, s);
            } else if s * s_u == 0.0 {
                break;
            } else {
                (eta_u, s_u) = (eta, s);
            }
            if s_l == s_u {
                break;
            }
        }
        eta
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const DEFAULTS: (f64, usize, f64) = (0.8, 10, 10.0);

    fn bisection() -> LineSearch {
        let (tol, max_iter, max_eta) = DEFAULTS;
        LineSearch::Bisection {
            tol,
            max_iter,
            max_eta,
        }
    }

    fn regula_falsi() -> LineSearch {
        let (tol, max_iter, max_eta) = DEFAULTS;
        LineSearch::RegulaFalsi {
            tol,
            max_iter,
            max_eta,
        }
    }

    /// Runs `resolve` on `s(eta) = s0 * f(eta)` and returns the accepted `eta` and every `eta` evaluated.
    fn run(ls: LineSearch, s0: f64, f: impl Fn(f64) -> f64) -> (f64, Vec<f64>) {
        let mut evaluated = Vec::new();
        let eta = ls.resolve(s0, s0 * f(1.0), |eta| {
            evaluated.push(eta);
            s0 * f(eta)
        });
        (eta, evaluated)
    }

    /// `|s1/s0| <= tol`: no search, `eta = 1`, nothing evaluated. Also when `s1 == s0`.
    #[test]
    fn a_small_enough_ratio_skips_the_search() {
        for ls in [bisection(), regula_falsi()] {
            assert_eq!(run(ls, 2.0, |eta| 1.0 - 0.25 * eta), (1.0, vec![]));
            assert_eq!(run(ls, 2.0, |_| 1.0), (1.0, vec![]));
        }
    }

    /// `tol` is a ratio to `s0`: scaling every `s` by 1e9 evaluates the same step sizes.
    #[test]
    fn the_tolerance_is_relative_to_s0() {
        for ls in [bisection(), regula_falsi()] {
            let f = |eta: f64| 1.0 - eta / 0.3;
            assert_eq!(run(ls, 1.0, f), run(ls, 1e9, f));
        }
    }

    /// Same sign at `eta = 1`: grow `eta` fourfold and stop at the first `|s/s0| < tol` (root at 6:
    /// `s(4)/s0 = 1/3`).
    #[test]
    fn expansion_stops_as_soon_as_the_ratio_is_small() {
        for ls in [bisection(), regula_falsi()] {
            assert_eq!(run(ls, 1.0, |eta| 1.0 - eta / 6.0), (4.0, vec![4.0]));
        }
    }

    /// No sign change up to `max_eta` (the last expansion overshoots it, as in OpenSees): back to 1.
    #[test]
    fn no_bracket_falls_back_to_the_full_step() {
        for ls in [bisection(), regula_falsi()] {
            assert_eq!(run(ls, 1.0, |_| 0.9 + 1e-3), (1.0, vec![4.0, 16.0]));
        }
    }

    /// Overshoot (root at 0.3): bisection halves until `|s/s0| <= tol`; false position on a linear `s`
    /// lands on the root at once.
    #[test]
    fn refinement_bisects_or_interpolates() {
        let f = |eta: f64| 1.0 - eta / 0.3;
        assert_eq!(run(bisection(), 1.0, f), (0.5, vec![0.5]));
        let (eta, evaluated) = run(regula_falsi(), 1.0, f);
        assert!(
            (eta - 0.3).abs() < 1e-15 && evaluated.len() == 1,
            "{eta} {evaluated:?}"
        );
    }

    /// False position never goes below `MIN_ETA` (root at 0.05): it clamps to 0.1 and stops once the
    /// clamped step repeats.
    #[test]
    fn regula_falsi_keeps_eta_above_min_eta() {
        assert_eq!(
            run(regula_falsi(), 1.0, |eta| 1.0 - eta / 0.05),
            (0.1, vec![0.1])
        );
    }
}
