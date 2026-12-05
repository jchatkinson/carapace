use std::collections::HashMap;
use std::hash::Hash;

use slotmap::new_key_type;

use super::{ElementId, NodeId, NDF};

new_key_type! {
    /// Generational index into `Domain`'s load-pattern store.
    pub struct LoadPatternId;
}

/// The pseudo-time-to-load-factor function a `LoadPattern` scales its
/// reference loads by — Xara/OpenSees's `TimeSeries` family, cut down to
/// exactly the three shapes Carapace's scope actually needs (`Trig`/
/// `Rectangular`/`Pulse` etc. are for shaping a *dynamic* excitation
/// pattern, not a quasi-static load/displacement protocol — out of scope
/// until something needs them). Closed enum.
#[derive(Debug, Clone)]
pub enum LoadSeries {
    /// `factor(t) = 1.0` for every `t` — the pattern is always fully
    /// applied, independent of pseudo-time.
    Constant,
    /// `factor(t) = slope * t`. `slope: 1.0` reproduces the single-pattern,
    /// `load_factor`-scales-everything behavior every `Analysis` had before
    /// multi-pattern support existed.
    Linear { slope: f64 },
    /// Piecewise-linear interpolation between `(times[i], factors[i])`
    /// control points — Xara's `PathSeries`/`PathTimeSeries`. This is the
    /// load-path / quasi-static cyclic-protocol vehicle: drive it with
    /// `Integrator::LoadControl` (stepping pseudo-time along `times`) for a
    /// load-controlled protocol, or read an accelerogram's acceleration
    /// values into `factors` for `GroundMotion`. Holds the last point's
    /// value beyond the last control point (Xara's `useLast` default),
    /// and the first point's value before the first. `times` must be
    /// sorted ascending and the same length as `factors` — not enforced by
    /// the type (a malformed path is a model-construction error, not a
    /// runtime failure, same class as `AnalysisBuilder::build`'s
    /// `ConstraintHandler` assertion).
    Path { times: Vec<f64>, factors: Vec<f64> },
    /// OpenSees accelerogram bounds: zero before the first sample and after the last,
    /// unless use_last holds the last value.
    BoundedPath {
        times: Vec<f64>,
        factors: Vec<f64>,
        use_last: bool,
    },
}

impl LoadSeries {
    /// The series' factor at `pseudo_time` (a period, for a response spectrum).
    pub fn factor(&self, pseudo_time: f64) -> f64 {
        match self {
            LoadSeries::Constant => 1.0,
            LoadSeries::Linear { slope } => slope * pseudo_time,
            LoadSeries::Path { times, factors } => path_interpolate(times, factors, pseudo_time),
            LoadSeries::BoundedPath {
                times,
                factors,
                use_last,
            } => {
                if pseudo_time < times[0] || (!use_last && pseudo_time > times[times.len() - 1]) {
                    0.0
                } else {
                    path_interpolate(times, factors, pseudo_time)
                }
            }
        }
    }

    /// `d(factor)/d(pseudo_time)` at `pseudo_time` — what `Integrator::
    /// DisplacementControl`'s unit-load technique needs (it must know how
    /// the load *responds* to a unit pseudo-time increment, not its
    /// current value). Zero for `Constant` (doesn't respond to pseudo-time
    /// at all — same reason a `hold_pattern_constant`-frozen pattern is
    /// excluded from the sensitivity sum entirely, see `Domain::
    /// assemble_reference_load_sensitivity`), `slope` for `Linear`, the
    /// active segment's slope for `Path`.
    pub(crate) fn slope(&self, pseudo_time: f64) -> f64 {
        match self {
            LoadSeries::Constant => 0.0,
            LoadSeries::Linear { slope } => *slope,
            LoadSeries::Path { times, factors }
            | LoadSeries::BoundedPath { times, factors, .. } => {
                path_slope(times, factors, pseudo_time)
            }
        }
    }
}

fn path_segment(times: &[f64], pseudo_time: f64) -> usize {
    // Index `i` such that `pseudo_time` falls in `[times[i], times[i+1])`,
    // clamped to the path's first/last segment outside its range (Xara's
    // `useLast`/pre-first-point behavior). `times` has at least 2 entries
    // here (the `times.len() == 1` case is handled by callers before this
    // is reached).
    let n = times.partition_point(|&t| t <= pseudo_time);
    n.saturating_sub(1).min(times.len() - 2)
}

fn path_interpolate(times: &[f64], factors: &[f64], pseudo_time: f64) -> f64 {
    if times.len() == 1 {
        return factors[0];
    }
    let i = path_segment(times, pseudo_time);
    let (t0, t1) = (times[i], times[i + 1]);
    let (f0, f1) = (factors[i], factors[i + 1]);
    if pseudo_time <= t0 {
        f0
    } else if pseudo_time >= t1 {
        f1
    } else {
        f0 + (f1 - f0) * (pseudo_time - t0) / (t1 - t0)
    }
}

fn path_slope(times: &[f64], factors: &[f64], pseudo_time: f64) -> f64 {
    if times.len() == 1 {
        return 0.0;
    }
    let i = path_segment(times, pseudo_time);
    let (t0, t1) = (times[i], times[i + 1]);
    if pseudo_time < t0 || pseudo_time > t1 {
        return 0.0; // held constant outside the path's range — no response to pseudo-time there
    }
    (factors[i + 1] - factors[i]) / (t1 - t0)
}

/// The load on a 2D element: an additive accumulator with one field group per
/// load kind, so that the sum of every pattern's load on an element (each
/// scaled by its factor) is just a field-wise sum. `Uniform + Body` is simply
/// both fields set. Which kinds an element accepts is decided by
/// `ElementOps::accepts_load`, checked by `Domain::validate` before any load
/// is accumulated.
///
/// Component frames differ by kind: `beam_uniform` is in the element's
/// *local* axes (local `x` is the member axis), as in OpenSees's
/// `-beamUniform`; `body`, `edge_traction` and `edge_pressure` are in *global*
/// axes (pressure along the inward normal).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ElementLoad {
    /// Stud wall: scales one of the wall's pre-discretized load cases.
    pub wall: Option<WallCaseLoad>,
    /// Beam-columns: uniform load (force/length) `[wx, wy]`, `wx` along the
    /// member axis and `wy` transverse in local +y.
    pub beam_uniform: [f64; 2],
    /// Beam-columns: linear taper on top of `beam_uniform`, as the *change* in intensity from node i to
    /// node j `[dwx, dwy]`, so the load is `beam_uniform + beam_taper * s / L` at distance `s` from node i.
    /// A trapezoid with end intensities `wI`, `wJ` is `beam_uniform = wI`, `beam_taper = wJ - wI`.
    /// Only `ElasticBeamColumn` applies it; other beam-columns reject a nonzero taper.
    pub beam_taper: [f64; 2],
    /// Continuum elements: body force per unit volume `[bx, by]`.
    pub body: [f64; 2],
    /// Continuum elements: traction `[tx, ty]` per unit edge length on edge
    /// `k`, which joins local node `k` to `k + 1`.
    pub edge_traction: [[f64; 2]; 4],
    /// Continuum elements: pressure on edge `k`, positive acting into the
    /// element along the inward normal.
    pub edge_pressure: [f64; 4],
}

/// A stud wall's load case `case` (an index into the wall's own list of cases) scaled by `factor`. A pattern
/// carries at most one per wall, since `ElementLoad` is `Copy`; adding two loads of different cases on one wall in
/// one pattern gives [`WallCaseLoad::MIXED`], which `Domain::validate` rejects. Several patterns may load a wall,
/// each with its own case: the domain keeps their factors as a list (`effective_load`), so there is no cap.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallCaseLoad {
    pub case: u32,
    pub factor: f64,
}

impl WallCaseLoad {
    /// What adding two wall loads of different cases gives; never a valid case.
    pub const MIXED: WallCaseLoad = WallCaseLoad {
        case: u32::MAX,
        factor: 0.0,
    };

    /// Sum of two optional wall loads (same case adds factors; different cases are `MIXED`).
    fn add(a: Option<Self>, b: Option<Self>) -> Option<Self> {
        match (a, b) {
            (Some(x), Some(y)) if x.case == y.case => Some(WallCaseLoad {
                case: x.case,
                factor: x.factor + y.factor,
            }),
            (Some(_), Some(_)) => Some(Self::MIXED),
            (x, None) | (None, x) => x,
        }
    }
}

impl ElementLoad {
    /// A uniform beam load (the former `ElementLoad::Uniform { wx, wy }`).
    pub fn uniform(wx: f64, wy: f64) -> Self {
        ElementLoad {
            beam_uniform: [wx, wy],
            ..Default::default()
        }
    }

    /// A linearly varying (trapezoidal) beam load: intensity `(wx_i, wy_i)` at node i and `(wx_j, wy_j)` at node j.
    pub fn trapezoid(wx_i: f64, wy_i: f64, wx_j: f64, wy_j: f64) -> Self {
        ElementLoad {
            beam_uniform: [wx_i, wy_i],
            beam_taper: [wx_j - wx_i, wy_j - wy_i],
            ..Default::default()
        }
    }

    /// A body force per unit volume in global axes.
    pub fn body(bx: f64, by: f64) -> Self {
        ElementLoad {
            body: [bx, by],
            ..Default::default()
        }
    }

    /// A global-axes traction per unit length on edge `edge` (`0..4`).
    pub fn edge_traction(edge: usize, tx: f64, ty: f64) -> Self {
        let mut load = ElementLoad::default();
        load.edge_traction[edge] = [tx, ty];
        load
    }

    /// A pressure on edge `edge` (`0..4`), positive into the element.
    pub fn edge_pressure(edge: usize, pressure: f64) -> Self {
        let mut load = ElementLoad::default();
        load.edge_pressure[edge] = pressure;
        load
    }

    /// Whether any beam-load field is nonzero.
    pub fn has_beam(&self) -> bool {
        self.beam_uniform != [0.0; 2] || self.has_taper()
    }

    /// Whether the beam load varies along the member.
    pub fn has_taper(&self) -> bool {
        self.beam_taper != [0.0; 2]
    }

    /// Whether the body force is nonzero.
    pub fn has_body(&self) -> bool {
        self.body != [0.0; 2]
    }

    /// Whether any edge `>= edges` carries a traction or pressure.
    pub fn has_edge_from(&self, edges: usize) -> bool {
        (edges..4).any(|k| self.edge_traction[k] != [0.0; 2] || self.edge_pressure[k] != 0.0)
    }

    /// Whether any edge carries a traction or pressure.
    pub fn has_edge(&self) -> bool {
        self.has_edge_from(0)
    }

    /// Whether a stud-wall load case is selected.
    pub fn has_wall(&self) -> bool {
        self.wall.is_some()
    }
}

impl std::ops::Add for ElementLoad {
    type Output = ElementLoad;

    /// Field-wise sum — several loads on one element accumulate, as in OpenSees.
    fn add(self, other: ElementLoad) -> ElementLoad {
        ElementLoad {
            beam_uniform: std::array::from_fn(|i| self.beam_uniform[i] + other.beam_uniform[i]),
            beam_taper: std::array::from_fn(|i| self.beam_taper[i] + other.beam_taper[i]),
            body: std::array::from_fn(|i| self.body[i] + other.body[i]),
            edge_traction: std::array::from_fn(|k| {
                std::array::from_fn(|i| self.edge_traction[k][i] + other.edge_traction[k][i])
            }),
            edge_pressure: std::array::from_fn(|k| self.edge_pressure[k] + other.edge_pressure[k]),
            wall: WallCaseLoad::add(self.wall, other.wall),
        }
    }
}

/// Scalar view of an element load's components (local axes), for recording
/// the load an element actually carries at some pseudo-time.
pub trait ElementLoadComponents {
    /// Number of components (`ElementLoad`: 2, `ElementLoad3`: 3); the bound a
    /// recorder's `component` index is checked against.
    const COUNT: usize;

    /// Component `index` (`ElementLoad`: `0` = `wx`, `1` = `wy`;
    /// `ElementLoad3`: `0..3` = `wx`, `wy`, `wz`); `0.0` past the last.
    fn component(&self, index: usize) -> f64;

    /// The stud-wall case this load selects (empty for kinds without one).
    fn wall_cases(&self) -> &[WallCaseLoad] {
        &[]
    }
}

/// Component layout: `[wx, wy, bx, by, t0x, t0y, p0, t1x, t1y, p1, t2x, t2y, p2, t3x, t3y, p3]`
/// (beam uniform, body force, then traction and pressure per edge), then `[dwx, dwy]` (the beam taper).
impl ElementLoadComponents for ElementLoad {
    const COUNT: usize = 18;

    fn component(&self, index: usize) -> f64 {
        match index {
            0 | 1 => self.beam_uniform[index],
            2 | 3 => self.body[index - 2],
            4..=15 => {
                let (edge, slot) = ((index - 4) / 3, (index - 4) % 3);
                match slot {
                    0 | 1 => self.edge_traction[edge][slot],
                    _ => self.edge_pressure[edge],
                }
            }
            16 | 17 => self.beam_taper[index - 16],
            _ => 0.0,
        }
    }

    fn wall_cases(&self) -> &[WallCaseLoad] {
        self.wall.as_slice()
    }
}

/// Component layout: `[wx, wy, wz, bx, by, bz, pressure]` (beam uniform, shell body, shell pressure).
impl ElementLoadComponents for ElementLoad3 {
    const COUNT: usize = 7;

    fn component(&self, index: usize) -> f64 {
        match index {
            0..=2 => self.uniform[index],
            3..=5 => self.body[index - 3],
            6 => self.pressure,
            _ => 0.0,
        }
    }

    fn wall_cases(&self) -> &[WallCaseLoad] {
        self.wall.as_slice()
    }
}

impl std::ops::Mul<f64> for ElementLoad {
    type Output = ElementLoad;

    fn mul(self, factor: f64) -> ElementLoad {
        ElementLoad {
            beam_uniform: self.beam_uniform.map(|v| v * factor),
            beam_taper: self.beam_taper.map(|v| v * factor),
            body: self.body.map(|v| v * factor),
            edge_traction: self.edge_traction.map(|t| t.map(|v| v * factor)),
            edge_pressure: self.edge_pressure.map(|v| v * factor),
            wall: self.wall.map(|w| WallCaseLoad {
                factor: w.factor * factor,
                ..w
            }),
        }
    }
}

/// `ElementLoad`'s 3D counterpart: an additive accumulator, one field group per load kind.
/// `ElementOps::Load` for the 3D profile.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ElementLoad3 {
    /// Beam-columns: uniform load (force/length) in the member's local axes: `wx` along the
    /// member axis, `wy`/`wz` transverse in local +y/+z (`vec_xz` defines `y`/`z`).
    /// Xara/OpenSees's `Beam3dUniformLoad`.
    pub uniform: [f64; 3],
    /// Shells: body acceleration in global axes (a gravity vector `g` points down); the force
    /// per unit area is `+rho h b`. OpenSees' `ShellMITC4` applies `-rho h b` for the same
    /// `-selfWeight` factors, so exporters negate.
    pub body: [f64; 3],
    /// Shells: pressure per unit area, positive along the local normal `e3` (right-hand rule
    /// from the node order).
    pub pressure: f64,
    /// Stud wall: scales one of the wall's load cases (see [`ElementLoad::wall`]).
    pub wall: Option<WallCaseLoad>,
}

impl ElementLoad3 {
    /// A uniform beam load.
    pub const fn uniform(wx: f64, wy: f64, wz: f64) -> Self {
        ElementLoad3 {
            uniform: [wx, wy, wz],
            body: [0.0; 3],
            pressure: 0.0,
            wall: None,
        }
    }

    /// A shell self-weight (acceleration factors in global axes).
    pub fn body(bx: f64, by: f64, bz: f64) -> Self {
        ElementLoad3 {
            body: [bx, by, bz],
            ..Default::default()
        }
    }

    /// A shell pressure along the local normal.
    pub fn pressure(pressure: f64) -> Self {
        ElementLoad3 {
            pressure,
            ..Default::default()
        }
    }

    pub fn has_uniform(&self) -> bool {
        self.uniform != [0.0; 3]
    }

    pub fn has_body(&self) -> bool {
        self.body != [0.0; 3]
    }

    pub fn has_pressure(&self) -> bool {
        self.pressure != 0.0
    }

    pub fn has_wall(&self) -> bool {
        self.wall.is_some()
    }
}

impl std::ops::Add for ElementLoad3 {
    type Output = ElementLoad3;

    /// See `ElementLoad`'s `Add`.
    fn add(self, other: ElementLoad3) -> ElementLoad3 {
        ElementLoad3 {
            uniform: std::array::from_fn(|i| self.uniform[i] + other.uniform[i]),
            body: std::array::from_fn(|i| self.body[i] + other.body[i]),
            pressure: self.pressure + other.pressure,
            wall: WallCaseLoad::add(self.wall, other.wall),
        }
    }
}

impl std::ops::Mul<f64> for ElementLoad3 {
    type Output = ElementLoad3;

    fn mul(self, factor: f64) -> ElementLoad3 {
        ElementLoad3 {
            uniform: self.uniform.map(|v| v * factor),
            body: self.body.map(|v| v * factor),
            pressure: self.pressure * factor,
            wall: self.wall.map(|w| WallCaseLoad {
                factor: w.factor * factor,
                ..w
            }),
        }
    }
}

/// A named collection of reference loads (nodal and element), scaled by a
/// `LoadSeries` function of pseudo-time — Xara/OpenSees's `LoadPattern`.
/// `Domain` owns any number of these; multiple patterns coexist and sum
/// (`Domain::assemble_reference_load`), each independently scaled, so e.g.
/// gravity can be ramped to full scale and then held constant
/// (`Domain::hold_pattern_constant`) while a separate lateral pattern
/// continues ramping in a later analysis phase.
///
/// Generic over `NDOF` (nodal-load array size), the node/element ID types,
/// and `EL` (the element-load kind — `ElementLoad` for the planar profile,
/// `ElementLoad3` for the spatial one, matching `ElementOps::Load`). `NDOF` defaults to the planar profile so bare `LoadPattern`
/// keeps working unchanged, the same trick `Node`'s defaults use.
#[derive(Debug, Clone)]
pub(crate) struct LoadPattern<
    const NDOF: usize = NDF,
    NId = NodeId,
    EId = ElementId,
    EL = ElementLoad,
> where
    NId: Eq + Hash + Copy,
    EId: Eq + Hash + Copy,
{
    series: LoadSeries,
    scale_factor: f64,
    /// `Some(frozen_factor)` once `Domain::hold_pattern_constant` has been
    /// called — computed once, at freeze time, from the exact pseudo-time
    /// the caller was at (not lazily cached on every assemble call, which
    /// would require `assemble_reference_load` to take `&mut self`). `None` means
    /// "still driven by `series`".
    frozen_factor: Option<f64>,
    nodal_loads: HashMap<NId, [f64; NDOF]>,
    element_loads: HashMap<EId, EL>,
}

impl<const NDOF: usize, NId, EId, EL> LoadPattern<NDOF, NId, EId, EL>
where
    NId: Eq + Hash + Copy,
    EId: Eq + Hash + Copy,
    EL: Copy + std::ops::Add<Output = EL>,
{
    pub(crate) fn has_element_loads(&self) -> bool {
        !self.element_loads.is_empty()
    }

    pub(crate) fn new(series: LoadSeries) -> Self {
        LoadPattern {
            series,
            scale_factor: 1.0,
            frozen_factor: None,
            nodal_loads: HashMap::new(),
            element_loads: HashMap::new(),
        }
    }

    pub(crate) fn with_scale_factor(mut self, scale_factor: f64) -> Self {
        self.scale_factor = scale_factor;
        self
    }

    pub(crate) fn set_scale_factor(&mut self, scale_factor: f64) {
        self.scale_factor = scale_factor;
    }

    pub(crate) fn factor(&self, pseudo_time: f64) -> f64 {
        self.frozen_factor
            .unwrap_or_else(|| self.series.factor(pseudo_time) * self.scale_factor)
    }

    /// Zero once frozen (see `LoadSeries::slope`) — a frozen
    /// pattern doesn't respond to further pseudo-time change.
    pub(crate) fn sensitivity(&self, pseudo_time: f64) -> f64 {
        if self.frozen_factor.is_some() {
            0.0
        } else {
            self.series.slope(pseudo_time) * self.scale_factor
        }
    }

    /// Whether this pattern still follows a `LoadSeries::Path` — arc-length
    /// continuation rejects these, since a path's slope isn't valid across
    /// a load reversal or a breakpoint.
    pub(crate) fn is_unfrozen_path(&self) -> bool {
        self.frozen_factor.is_none()
            && matches!(
                self.series,
                LoadSeries::Path { .. } | LoadSeries::BoundedPath { .. }
            )
    }

    pub(crate) fn hold_constant(&mut self, pseudo_time: f64) {
        self.frozen_factor = Some(self.factor(pseudo_time));
    }

    pub(crate) fn add_nodal_load(&mut self, node: NId, dof: usize, value: f64) {
        self.nodal_loads.entry(node).or_insert([0.0; NDOF])[dof] = value;
    }

    /// Adds `load` to whatever this pattern already applies to `element`
    /// (loads accumulate rather than replace).
    pub(crate) fn add_element_load(&mut self, element: EId, load: EL) {
        self.element_loads
            .entry(element)
            .and_modify(|existing| *existing = *existing + load)
            .or_insert(load);
    }

    pub(crate) fn nodal_load(&self, node: NId) -> Option<&[f64; NDOF]> {
        self.nodal_loads.get(&node)
    }

    pub(crate) fn element_loads(&self) -> impl Iterator<Item = (&EId, &EL)> {
        self.element_loads.iter()
    }

    pub(crate) fn element_load(&self, element: EId) -> Option<&EL> {
        self.element_loads.get(&element)
    }
}

/// Patterns that currently contribute element loads, each with its factor
/// at `pseudo_time` — computed once per assembly so the per-element lookup
/// below doesn't re-evaluate every pattern's time series per element.
pub(crate) fn active_element_patterns<'a, const NDOF: usize, NId, EId, EL>(
    patterns: impl Iterator<Item = &'a LoadPattern<NDOF, NId, EId, EL>>,
    pseudo_time: f64,
) -> Vec<(f64, &'a LoadPattern<NDOF, NId, EId, EL>)>
where
    NId: Eq + Hash + Copy + 'a,
    EId: Eq + Hash + Copy + 'a,
    EL: Copy + std::ops::Add<Output = EL> + 'a,
{
    patterns
        .filter(|pattern| pattern.has_element_loads())
        .map(|pattern| (pattern.factor(pseudo_time), pattern))
        .filter(|(factor, _)| *factor != 0.0)
        .collect()
}

/// An element's *effective* load: every active pattern's load on it, each
/// scaled by that pattern's factor, summed — `None` if no active pattern
/// loads it. What state-dependent elements (`ForceBeamColumn`) need inside
/// their own state determination. Its `wall` field is meaningless (see `effective_load`).
pub(crate) fn effective_element_load<const NDOF: usize, NId, EId, EL>(
    active: &[(f64, &LoadPattern<NDOF, NId, EId, EL>)],
    element: EId,
) -> Option<EL>
where
    NId: Eq + Hash + Copy,
    EId: Eq + Hash + Copy,
    EL: Copy + std::ops::Add<Output = EL> + std::ops::Mul<f64, Output = EL> + ElementLoadComponents,
{
    effective_load(active, element).0
}

/// `effective_element_load` plus the list of stud-wall cases the active patterns select on `element`, each
/// factor already scaled by its pattern's factor. A wall's state depends on the sum over these (patterns select
/// different cases, which a single `ElementLoad::wall` cannot add), so the walls take the list; the list is
/// empty for every other element.
/// The wall cases active on one element: inline (no allocation) up to 8 loaded patterns, which keeps the
/// assembly loop allocation-free in practice without capping how many patterns may load a wall.
pub(crate) type WallCases = smallvec::SmallVec<[WallCaseLoad; 8]>;

pub(crate) fn effective_load<const NDOF: usize, NId, EId, EL>(
    active: &[(f64, &LoadPattern<NDOF, NId, EId, EL>)],
    element: EId,
) -> (Option<EL>, WallCases)
where
    NId: Eq + Hash + Copy,
    EId: Eq + Hash + Copy,
    EL: Copy + std::ops::Add<Output = EL> + std::ops::Mul<f64, Output = EL> + ElementLoadComponents,
{
    let mut total: Option<EL> = None;
    let mut cases = WallCases::new();
    for (factor, pattern) in active {
        if let Some(load) = pattern.element_load(element) {
            let scaled = *load * *factor;
            cases.extend_from_slice(scaled.wall_cases());
            total = Some(match total {
                Some(sum) => sum + scaled,
                None => scaled,
            });
        }
    }
    (total, cases)
}

#[cfg(test)]
mod bounded_path_tests {
    use super::LoadSeries;

    /// OpenSees-style accelerogram bounds, interpolation and useLast; exact arithmetic.
    #[test]
    fn bounded_accelerogram_is_zero_outside_its_samples() {
        for use_last in [false, true] {
            let path = LoadSeries::BoundedPath {
                times: vec![1.0, 2.0],
                factors: vec![2.0, 4.0],
                use_last,
            };
            assert_eq!(path.factor(0.0), 0.0);
            assert_eq!(path.factor(1.0), 2.0);
            assert_eq!(path.factor(1.5), 3.0);
            assert_eq!(path.factor(2.0), 4.0);
            assert_eq!(path.factor(3.0), if use_last { 4.0 } else { 0.0 });
            assert_eq!(path.slope(0.0), 0.0);
            assert_eq!(path.slope(1.5), 2.0);
            assert_eq!(path.slope(3.0), 0.0);
        }
    }
}
