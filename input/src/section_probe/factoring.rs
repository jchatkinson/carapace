//! Resistance factors applied to section resultants, for factored PMM surfaces.
//!
//! - [`Factoring::Groups`]: one factor per fiber group (CSA A23.3: concrete and steel resistance factors).
//! - [`Factoring::Aci`]: a single `phi` from the largest tensile strain among the fibers of `bar_group`
//!   (ACI 318: `phi_compression` at or below `eps_y`, `phi_tension` at or above `eps_tl`, linear between). The
//!   resultants are scaled by that `phi`. An optional [`AciAxialCap`] limits that `phi` in the band of nominal
//!   compression between `0.1 f'c Ag` and `Pn,bal` (ACI 318-25 21.2.2.3).
//!
//! The factored state is a function of the strain state alone, like the nominal one, so the isoline solver can
//! work in factored space directly.

use serde::{Deserialize, Serialize};

use super::{SectionProbe, SectionResponse};

#[derive(Debug, Clone, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum Factoring {
    /// `factors[g]` multiplies the force of every fiber in group `g`.
    Groups { factors: Vec<f64> },
    Aci {
        bar_group: u32,
        phi_tension: f64,
        phi_compression: f64,
        /// Yield strain of the reinforcement.
        eps_y: f64,
        /// Tension-controlled strain limit.
        #[serde(default = "default_eps_tl")]
        eps_tl: f64,
        /// ACI 318-25 21.2.2.3 limit on `phi` against the nominal axial force; none for ACI 318-19.
        #[serde(default)]
        axial_cap: Option<AciAxialCap>,
    },
}

/// ACI 318-25 21.2.2.3: for `0.1 f'c Ag <= Pn <= Pn,bal`, `phi` may not exceed the straight line from `phi_low` at
/// `0.1 f'c Ag` to `phi_compression` at `Pn,bal`. Forces follow the probe's sign convention (compression
/// negative), so `n_low = -0.1 f'c Ag` and the band is `n_bal <= n <= n_low`.
///
/// `Pn,bal` depends on the orientation of the neutral axis. `n_bal[k]` is the balanced nominal axial force whose
/// most compressed side faces the direction `2 pi k / len` in the probe's `(y, z)` plane, the profile angle `theta`
/// of [`SectionProbe::profile_state`] with the compression strain at the largest `r`; between entries it is
/// interpolated linearly around the full turn. A non-finite entry (no bar in tension at balance) leaves that
/// direction uncapped, as does a band that is empty (`n_bal >= n_low`, the commentary's `Pn,bal < 0.1 f'c Ag`).
#[derive(Debug, Clone, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct AciAxialCap {
    /// `-0.1 f'c Ag`.
    pub n_low: f64,
    /// `phi` at `n_low` (0.9).
    pub phi_low: f64,
    /// Balanced nominal axial force for equally spaced compression-side directions over a full turn.
    pub n_bal: Vec<f64>,
}

impl AciAxialCap {
    /// Balanced axial force for the compression-side direction `theta`, interpolated around the table.
    fn n_bal_at(&self, theta: f64) -> f64 {
        let len = self.n_bal.len();
        if len == 0 {
            return f64::NAN;
        }
        let t = theta.rem_euclid(std::f64::consts::TAU) / std::f64::consts::TAU * len as f64;
        let k = (t.floor() as usize).min(len - 1);
        let f = t - k as f64;
        let (a, b) = (self.n_bal[k], self.n_bal[(k + 1) % len]);
        if f == 0.0 {
            a
        } else {
            a + (b - a) * f
        }
    }

    /// The `phi` limit at nominal axial force `n` and strain gradient `(kz, ky)`; `None` outside the band.
    pub fn limit(&self, phi_compression: f64, n: f64, kz: f64, ky: f64) -> Option<f64> {
        if kz == 0.0 && ky == 0.0 {
            return None; // uniform strain: no neutral axis
        }
        // the strain falls fastest towards the compression side, along (kz, -ky) in (y, z)
        let n_bal = self.n_bal_at((-ky).atan2(kz));
        if !(n_bal.is_finite() && n_bal < self.n_low && n >= n_bal && n <= self.n_low) {
            return None;
        }
        Some(
            self.phi_low
                + (n - self.n_low) / (n_bal - self.n_low) * (phi_compression - self.phi_low),
        )
    }
}

fn default_eps_tl() -> f64 {
    0.005
}

/// Factored resultants and the factors behind them.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct FactoredResponse {
    pub response: SectionResponse,
    /// `phi` for [`Factoring::Aci`].
    pub phi: Option<f64>,
    /// Largest tensile strain of the bar group for [`Factoring::Aci`] (zero if none is in tension).
    pub eps_t: Option<f64>,
}

impl Factoring {
    /// An ACI factoring whose `bar_group` has no fibers (a section without reinforcement) is valid: no bar is in
    /// tension, so `phi` is `phi_compression`.
    pub(super) fn validate(&self, group_count: usize) -> Result<(), String> {
        match self {
            Factoring::Groups { factors } if factors.len() < group_count => Err(format!(
                "factoring needs one factor per fiber group ({group_count}), got {}",
                factors.len()
            )),
            _ => Ok(()),
        }
    }

    /// ACI `phi` from the bar group's largest tensile strain `eps_t`, limited by the axial cap (if any) at the
    /// nominal axial force `n` and strain gradient `(kz, ky)`.
    fn aci_phi(&self, eps_t: f64, n: f64, kz: f64, ky: f64) -> f64 {
        let Factoring::Aci {
            phi_tension,
            phi_compression,
            eps_y,
            eps_tl,
            axial_cap,
            ..
        } = self
        else {
            return 1.0;
        };
        let eps_y = eps_y.max(0.0);
        let phi = if eps_t >= *eps_tl {
            *phi_tension
        } else if eps_t <= eps_y {
            *phi_compression
        } else {
            phi_compression + (eps_t - eps_y) / (eps_tl - eps_y) * (phi_tension - phi_compression)
        };
        match axial_cap
            .as_ref()
            .and_then(|cap| cap.limit(*phi_compression, n, kz, ky))
        {
            Some(limit) => phi.min(limit),
            None => phi,
        }
    }
}

impl SectionProbe {
    /// Factored resultants at `(eps0, kz, ky)`.
    pub fn evaluate_factored(
        &self,
        factoring: &Factoring,
        eps0: f64,
        kz: f64,
        ky: f64,
    ) -> FactoredResponse {
        match factoring {
            Factoring::Groups { factors } => {
                let (mut n, mut mz, mut my) = (0.0, 0.0, 0.0);
                for i in 0..self.y.len() {
                    let force = factors[self.group[i] as usize] * self.fiber_force(i, eps0, kz, ky);
                    n += force;
                    mz -= self.y[i] * force;
                    my += self.z[i] * force;
                }
                FactoredResponse {
                    response: SectionResponse::new(n, mz, my),
                    phi: None,
                    eps_t: None,
                }
            }
            Factoring::Aci { bar_group, .. } => {
                let (mut n, mut mz, mut my, mut eps_t) = (0.0, 0.0, 0.0, 0.0f64);
                for i in 0..self.y.len() {
                    let force = self.fiber_force(i, eps0, kz, ky);
                    n += force;
                    mz -= self.y[i] * force;
                    my += self.z[i] * force;
                    if self.group[i] == *bar_group {
                        eps_t = eps_t.max(eps0 - self.y[i] * kz + self.z[i] * ky);
                    }
                }
                let phi = factoring.aci_phi(eps_t, n, kz, ky);
                FactoredResponse {
                    response: SectionResponse::new(phi * n, phi * mz, phi * my),
                    phi: Some(phi),
                    eps_t: Some(eps_t),
                }
            }
        }
    }

    /// Nominal and factored resultants at `(eps0, kz, ky)` from a single sweep over the fibers (`evaluate` and
    /// `evaluate_factored` each sweep them once). Without a factoring the factored response is the nominal one.
    pub fn evaluate_pair(
        &self,
        factoring: Option<&Factoring>,
        eps0: f64,
        kz: f64,
        ky: f64,
    ) -> (SectionResponse, FactoredResponse) {
        let (mut n, mut mz, mut my) = (0.0, 0.0, 0.0);
        let (mut fnn, mut fmz, mut fmy) = (0.0, 0.0, 0.0);
        let mut eps_t = 0.0f64;
        let bar_group = match factoring {
            Some(Factoring::Aci { bar_group, .. }) => Some(*bar_group),
            _ => None,
        };
        let factors = match factoring {
            Some(Factoring::Groups { factors }) => Some(factors),
            _ => None,
        };
        let kmag = kz.hypot(ky);
        for i in 0..self.y.len() {
            let force = self.fiber_force_k(i, eps0, kz, ky, kmag);
            let (dmz, dmy) = (-self.y[i] * force, self.z[i] * force);
            n += force;
            mz += dmz;
            my += dmy;
            if let Some(factors) = factors {
                let k = factors[self.group[i] as usize];
                fnn += k * force;
                fmz += k * dmz;
                fmy += k * dmy;
            }
            if bar_group == Some(self.group[i]) {
                eps_t = eps_t.max(eps0 - self.y[i] * kz + self.z[i] * ky);
            }
        }
        let nominal = SectionResponse::new(n, mz, my);
        let factored = match factoring {
            None => FactoredResponse {
                response: nominal,
                phi: None,
                eps_t: None,
            },
            Some(Factoring::Groups { .. }) => FactoredResponse {
                response: SectionResponse::new(fnn, fmz, fmy),
                phi: None,
                eps_t: None,
            },
            Some(f @ Factoring::Aci { .. }) => {
                let phi = f.aci_phi(eps_t, n, kz, ky);
                FactoredResponse {
                    response: SectionResponse::new(phi * n, phi * mz, phi * my),
                    phi: Some(phi),
                    eps_t: Some(eps_t),
                }
            }
        };
        (nominal, factored)
    }
}
