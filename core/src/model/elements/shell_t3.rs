//! `ShellT3`: the shear-deformable 3-node flat shell (OpenSees `ASDShellT3`), six DOFs per node (18 total), with its
//! default 3-point rule or, for compatibility, its 1-point `-reducedIntegration` rule.
//!
//! - **Membrane**: the ANDeS optimal triangle with drilling freedoms: the basic (constant-strain) part with the
//!   drilling lumping factor `alpha_b = 3/2`, plus the higher-order natural strains with the optimal `beta_1..9`.
//!   The higher-order strains enter the strain-displacement matrix scaled by `sqrt(9/8)`. It has full rank, so there is
//!   no drilling penalty.
//! - **Bending**: linear rotations, constant curvature.
//! - **Transverse shear**: the MITC3 assumed covariant shear strains, tied at the edge midpoints, scaled by
//!   `sqrt(h^2 / (h^2 + 0.1 l_max^2))` (`l_max` the longest edge), a shear stabilization that keeps thin plates free of
//!   locking. The recorded shear strain includes the scaling, as in OpenSees.
//! - **Reduced integration** ([`ShellT3Integration::Reduced`]): one point at the centroid, where the membrane is the
//!   basic ANDeS part only. Its spurious drilling modes are held by a Hughes-Brezzi penalty
//!   `k A (theta_z - omega)^2` plus a drilling-curvature term `k A 0.1 l_min^2 |grad theta_z|^2`, with
//!   `k = 0.233` times the section's in-plane shear stiffness (`l_min` the shortest edge), as in OpenSees. The
//!   recorded strains and resultants repeat the one point three times, as OpenSees reports them.
//!
//! The local frame (unless a user local x axis is given, see [`ShellT3::with_local_x`]), section
//! ordering, sign convention and bending-row negation are those of [`Shell3`](super::Shell3). These choices were fitted to OpenSeesPy's `ASDShellT3`: its element stiffness and its
//! Gauss-point strains and resultants agree to rounding (see `core/tests/shells/shell_t3.rs`). The mass is a row-sum
//! lumped translational mass, as for the other shells. `ASDShellT3`'s `-corotational` and `-drillingNL` options are not
//! reproduced (Carapace's shell sections are linear).

use std::sync::Arc;

use nalgebra::{Matrix3, SMatrix, SVector, Vector3};

use super::shell3::{frame, Frame};
use super::{DofMask, DofRef, ElementForce, NodeView, ShellResponse, TangentSink, VectorSink};
use crate::model::continuum::validate_triangle;
use crate::model::{ElementLoad3, Node3Id, ShellSection, ShellVector, SPATIAL_NDF, SPATIAL_NDIM};

type View<'a> = NodeView<'a, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>;
type Vec18 = SVector<f64, 18>;
type Mat18 = SMatrix<f64, 18, 18>;
type Bmat = SMatrix<f64, 8, 18>;
/// A 3x9 strain-displacement block over three DOFs per node.
type B39 = SMatrix<f64, 3, 9>;

/// ANDeS drilling lumping factor of the basic stiffness.
const ALPHA_B: f64 = 1.5;
/// The optimal ANDeS higher-order coefficients `beta_1..beta_9`.
const BETA: [f64; 9] = [1.0, 2.0, 1.0, 0.0, 1.0, -1.0, -1.0, -1.0, -2.0];
/// Shear stabilization: `h^2 / (h^2 + SHEAR_STABILIZATION l_max^2)`.
const SHEAR_STABILIZATION: f64 = 0.1;
/// Natural coordinates `(r, s)` of the transverse shear points (the edge midpoints 2-3, 1-2, 1-3), then the centroid
/// for the reduced rule.
const SHEAR_POINTS: [(f64, f64); 4] = [(0.5, 0.5), (0.5, 0.0), (0.0, 0.5), (1.0 / 3.0, 1.0 / 3.0)];
/// Reduced rule: the drilling penalty is this times the section's in-plane shear stiffness.
const DRILL_SCALE: f64 = 0.233;
/// Reduced rule: the drilling-curvature term is scaled by this times the squared shortest edge.
const DRILL_CURVATURE_SCALE: f64 = 0.1;

/// The integration rule of a [`ShellT3`] (OpenSees `ASDShellT3`'s default, or `-reducedIntegration`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum ShellT3Integration {
    /// Three points; the ANDeS membrane has full rank. The default, and the one to use.
    #[default]
    Full,
    /// One point at the centroid, with drilling stabilization. For compatibility with OpenSees models that use
    /// `-reducedIntegration`.
    Reduced,
}

#[derive(Debug, Clone)]
pub struct ShellT3 {
    pub nodes: [Node3Id; 3],
    sections: [ShellSection; 3],
    /// A user local x axis (OpenSees `-local`), projected onto the element's plane; `None` for the edge from node 0
    /// to node 1.
    local_x: Option<[f64; 3]>,
    integration: ShellT3Integration,
    /// Shared: it never changes once prepared, and it is most of the element (kilobytes), so copies of a model
    /// don't each carry one.
    cache: Option<Arc<Cache>>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Cache {
    /// Local axes `e1`, `e2`, `e3` in global components.
    axes: [Vector3<f64>; 3],
    /// Strain-displacement matrices of the generalized strains, in global DOFs.
    b: [Bmat; 3],
    /// Area of the element.
    area: f64,
    /// Integration weight (area) of each point: a third of the area each, or all of it on the first point for the
    /// reduced rule (whose three points are the same centroid).
    weights: [f64; 3],
    /// The reduced rule's drilling stabilization.
    drill: Option<Drill>,
}

/// The reduced rule's drilling stabilization, in global DOFs: `k A (bd . u)^2 + k A scale ((bhx . u)^2 + (bhy . u)^2)`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Drill {
    /// `omega - theta_z` at the centroid.
    bd: Vec18,
    /// `d theta_z / dx`, `d theta_z / dy`.
    bhx: Vec18,
    bhy: Vec18,
    /// `k A`.
    k_area: f64,
    /// `0.1 l_min^2`.
    scale: f64,
}

impl Drill {
    fn stiffness(&self) -> Mat18 {
        self.k_area
            * (self.bd * self.bd.transpose()
                + self.scale * (self.bhx * self.bhx.transpose() + self.bhy * self.bhy.transpose()))
    }
}

/// The membrane strain-displacement matrix at each of the three points, over `(u, v, theta_z)` per node, then the
/// basic part alone (its value at the centroid).
fn membrane(x: &[f64; 3], y: &[f64; 3], area: f64) -> Result<[B39; 4], &'static str> {
    let (x21, x32, x13) = (x[1] - x[0], x[2] - x[1], x[0] - x[2]);
    let (y21, y32, y13) = (y[1] - y[0], y[2] - y[1], y[0] - y[2]);
    let (x12, x23, x31) = (-x21, -x32, -x13);
    let (y12, y23, y31) = (-y21, -y32, -y13);
    let a6 = ALPHA_B / 6.0;
    let a3 = ALPHA_B / 3.0;
    // The basic lumping matrix L (9x3), transposed and divided by the area.
    #[rustfmt::skip]
    let lt = SMatrix::<f64, 9, 3>::from_row_slice(&[
        y23, 0.0, x32,
        0.0, x32, y23,
        a6 * y23 * (y13 - y21), a6 * x32 * (x31 - x12), a3 * (x31 * y13 - x12 * y21),
        y31, 0.0, x13,
        0.0, x13, y31,
        a6 * y31 * (y21 - y32), a6 * x13 * (x12 - x23), a3 * (x12 * y21 - x23 * y32),
        y12, 0.0, x21,
        0.0, x21, y12,
        a6 * y12 * (y32 - y13), a6 * x21 * (x23 - x31), a3 * (x23 * y32 - x31 * y13),
    ]);
    let basic: B39 = lt.transpose() * (0.5 / area);
    // Deviatoric nodal rotations: theta_i minus the rigid rotation of the constant-strain field.
    let mut te = B39::zeros();
    let rigid = [x32, y32, x13, y13, x21, y21];
    for i in 0..3 {
        for (n, pair) in rigid.chunks(2).enumerate() {
            te[(i, 3 * n)] = pair[0] / (4.0 * area);
            te[(i, 3 * n + 1)] = pair[1] / (4.0 * area);
        }
        te[(i, 3 * i + 2)] = 1.0;
    }
    // Natural strains along the sides 21, 32, 13 from the Cartesian strains, inverted.
    let side = |dx: f64, dy: f64| {
        let l2 = dx * dx + dy * dy;
        [dx * dx / l2, dy * dy / l2, dx * dy / l2]
    };
    let (s21, s32, s13) = (side(x21, y21), side(x32, y32), side(x13, y13));
    #[rustfmt::skip]
    let t = Matrix3::new(
        s21[0], s21[1], s21[2],
        s32[0], s32[1], s32[2],
        s13[0], s13[1], s13[2],
    );
    let t_inv = t.try_inverse().ok_or("degenerate shell geometry")?;
    let lens = [
        x21 * x21 + y21 * y21,
        x32 * x32 + y32 * y32,
        x13 * x13 + y13 * y13,
    ];
    let q = |idx: [usize; 9]| {
        Matrix3::from_fn(|r, c| 2.0 * area / 3.0 * BETA[idx[3 * r + c]] / lens[r])
    };
    let q1 = q([0, 1, 2, 3, 4, 5, 6, 7, 8]);
    let q2 = q([8, 6, 7, 2, 0, 1, 5, 3, 4]);
    let q3 = q([4, 5, 3, 7, 8, 6, 1, 2, 0]);
    let scale = (9.0f64 / 8.0).sqrt();
    // Point g sits at the midpoint of the side opposite node g.
    let higher = |q: Matrix3<f64>| -> B39 { scale * t_inv * q * te };
    Ok([
        basic + higher((q2 + q3) * 0.5),
        basic + higher((q1 + q3) * 0.5),
        basic + higher((q1 + q2) * 0.5),
        basic,
    ])
}

/// Constant curvature over `(w, theta_x, theta_y)` per node, with OpenSees' sign (`-kappa`), and the MITC3
/// transverse shear strain at the three shear points and the centroid (unscaled).
fn plate(x: &[f64; 3], y: &[f64; 3]) -> Result<(B39, [SMatrix<f64, 2, 9>; 4]), &'static str> {
    let (x21, x31, y21, y31) = (x[1] - x[0], x[2] - x[0], y[1] - y[0], y[2] - y[0]);
    let j = nalgebra::Matrix2::new(x21, y21, x31, y31);
    let ji = j.try_inverse().ok_or("degenerate shell geometry")?;
    let dn_r = [-1.0, 1.0, 0.0];
    let dn_s = [-1.0, 0.0, 1.0];
    let mut bend = B39::zeros();
    for i in 0..3 {
        let dx = ji[(0, 0)] * dn_r[i] + ji[(0, 1)] * dn_s[i];
        let dy = ji[(1, 0)] * dn_r[i] + ji[(1, 1)] * dn_s[i];
        // beta_x = theta_y, beta_y = -theta_x; OpenSees' curvature is the negative of beta's gradient.
        bend[(0, 3 * i + 2)] = -dx;
        bend[(1, 3 * i + 1)] = dy;
        bend[(2, 3 * i + 2)] = -dy;
        bend[(2, 3 * i + 1)] = dx;
    }
    // Covariant shear strains `gamma . g_r`, `gamma . g_s` of the displacement-based field at (r, s).
    let covariant = |r: f64, s: f64| {
        let n = [1.0 - r - s, r, s];
        let mut er = SVector::<f64, 9>::zeros();
        let mut es = SVector::<f64, 9>::zeros();
        for i in 0..3 {
            er[3 * i] = dn_r[i];
            es[3 * i] = dn_s[i];
            er[3 * i + 2] = n[i] * x21;
            er[3 * i + 1] = -n[i] * y21;
            es[3 * i + 2] = n[i] * x31;
            es[3 * i + 1] = -n[i] * y31;
        }
        (er, es)
    };
    let (er1, _) = covariant(0.5, 0.0);
    let (_, es2) = covariant(0.0, 0.5);
    let (er3, es3) = covariant(0.5, 0.5);
    let c = es3 - er3 - es2 + er1;
    let shear = SHEAR_POINTS.map(|(r, s)| {
        let ert = er1 - c * s;
        let est = es2 + c * r;
        let mut cov = SMatrix::<f64, 2, 9>::zeros();
        cov.set_row(0, &ert.transpose());
        cov.set_row(1, &est.transpose());
        ji * cov
    });
    Ok((bend, shear))
}

/// The element frame: `e3` the normal from the node order, `e1` the edge from node 0 to node 1 or `local_x` projected
/// onto the plane (`e1 = (e3 x v) x e3`, normalized, as OpenSees does), `e2 = e3 x e1`; and the nodes' in-plane
/// coordinates in it. The formulation is invariant under an in-plane rotation of the frame, so a user axis only
/// rotates the recorded strains and resultants (and the section's material axes), as OpenSees' `-local` does.
fn local_frame(coords: &[[f64; 3]; 3], local_x: Option<[f64; 3]>) -> Result<Frame, &'static str> {
    let (axes, xl) = frame(coords)?;
    let Some(v) = local_x else {
        return Ok((axes, xl));
    };
    let v = Vector3::from(v);
    let norm = v.norm();
    if !norm.is_finite() || norm == 0.0 {
        return Err("local x axis is not a finite, nonzero vector");
    }
    let e2 = axes[2].cross(&v);
    let n2 = e2.norm();
    if n2 <= 1e-12 * norm {
        return Err("local x axis is parallel to the shell normal");
    }
    let e2 = e2 / n2;
    let e1 = e2.cross(&axes[2]).normalize();
    let x: [Vector3<f64>; 3] = std::array::from_fn(|i| Vector3::from(coords[i]));
    Ok((
        [e1, e2, axes[2]],
        [
            std::array::from_fn(|i| x[i].dot(&e1)),
            std::array::from_fn(|i| x[i].dot(&e2)),
        ],
    ))
}

/// The geometry cache. `drill_stiffness` is the reduced rule's `k` (`0.233` times the in-plane shear stiffness).
fn geometry(
    coords: &[[f64; 3]; 3],
    thickness: f64,
    local_x: Option<[f64; 3]>,
    integration: ShellT3Integration,
    drill_stiffness: f64,
) -> Result<Cache, &'static str> {
    let (axes, xl) = local_frame(coords, local_x)?;
    let (x, y) = (xl[0], xl[1]);
    let area = 0.5 * ((x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]));
    let mem = membrane(&x, &y, area)?;
    let (bend, shear) = plate(&x, &y)?;
    let l_max2 = (0..3)
        .map(|i| {
            let j = (i + 1) % 3;
            (x[j] - x[i]).powi(2) + (y[j] - y[i]).powi(2)
        })
        .fold(0.0, f64::max);
    let h2 = thickness * thickness;
    let ks = (h2 / (h2 + SHEAR_STABILIZATION * l_max2)).sqrt();
    // Local -> global DOFs: each node's translations and rotations rotate with the axes.
    let mut t = Mat18::zeros();
    for j in 0..6 {
        for (r, axis) in axes.iter().enumerate() {
            for k in 0..3 {
                t[(3 * j + r, 3 * j + k)] = axis[k];
            }
        }
    }
    let reduced = integration == ShellT3Integration::Reduced;
    let b = std::array::from_fn(|point| {
        // The reduced rule's three points are all the centroid (index 3 of `mem` and `shear`).
        let g = if reduced { 3 } else { point };
        let mut local = Bmat::zeros();
        for i in 0..3 {
            for (k, col) in [0, 1, 5].into_iter().enumerate() {
                for r in 0..3 {
                    local[(r, 6 * i + col)] = mem[g][(r, 3 * i + k)];
                }
            }
            for k in 0..3 {
                for r in 0..3 {
                    local[(3 + r, 6 * i + 2 + k)] = bend[(r, 3 * i + k)];
                }
                for r in 0..2 {
                    local[(6 + r, 6 * i + 2 + k)] = ks * shear[g][(r, 3 * i + k)];
                }
            }
        }
        local * t
    });
    let drill = reduced.then(|| {
        let ji = nalgebra::Matrix2::new(x[1] - x[0], y[1] - y[0], x[2] - x[0], y[2] - y[0])
            .try_inverse()
            .expect("checked by plate()");
        let (dn_r, dn_s) = ([-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]);
        let mut local = [Vec18::zeros(); 3];
        for i in 0..3 {
            let dx = ji[(0, 0)] * dn_r[i] + ji[(0, 1)] * dn_s[i];
            let dy = ji[(1, 0)] * dn_r[i] + ji[(1, 1)] * dn_s[i];
            local[0][6 * i] = -0.5 * dy;
            local[0][6 * i + 1] = 0.5 * dx;
            local[0][6 * i + 5] = -1.0 / 3.0;
            local[1][6 * i + 5] = dx;
            local[2][6 * i + 5] = dy;
        }
        let [bd, bhx, bhy] = local.map(|v| t.transpose() * v);
        let l_min2 = (0..3)
            .map(|i| {
                let j = (i + 1) % 3;
                (0..3)
                    .map(|k| (coords[j][k] - coords[i][k]).powi(2))
                    .sum::<f64>()
            })
            .fold(f64::INFINITY, f64::min);
        Drill {
            bd,
            bhx,
            bhy,
            k_area: drill_stiffness * area,
            scale: DRILL_CURVATURE_SCALE * l_min2,
        }
    });
    let weights = if reduced {
        [area, 0.0, 0.0]
    } else {
        [area / 3.0; 3]
    };
    Ok(Cache {
        axes,
        b,
        area,
        weights,
        drill,
    })
}

/// `b` with the bending rows negated: OpenSees' section has a negative bending block, so the internal force uses
/// `B^T` with the curvature sign flipped back.
fn force_rows(b: &Bmat) -> Bmat {
    let mut f = *b;
    for r in 3..6 {
        for c in 0..18 {
            f[(r, c)] = -f[(r, c)];
        }
    }
    f
}

fn dofs(nodes: &[Node3Id; 3]) -> [DofRef<Node3Id>; 18] {
    std::array::from_fn(|a| (nodes[a / 6], (a % 6) as u8))
}

impl ShellT3 {
    pub fn new(nodes: [Node3Id; 3], section: ShellSection) -> Self {
        ShellT3 {
            nodes,
            sections: std::array::from_fn(|_| section.clone()),
            local_x: None,
            integration: ShellT3Integration::Full,
            cache: None,
        }
    }

    /// The same element with integration rule `integration`. Keep the default [`ShellT3Integration::Full`] unless a
    /// model must match OpenSees' `-reducedIntegration`.
    pub fn with_integration(mut self, integration: ShellT3Integration) -> Self {
        self.integration = integration;
        self.cache = None;
        self
    }

    /// The integration rule.
    pub fn integration(&self) -> ShellT3Integration {
        self.integration
    }

    /// The same element with a user local x axis (OpenSees `-local x1 x2 x3`), projected onto the element's plane.
    /// It sets the axes of the recorded strains and resultants and of the section's stiffness modifiers. A zero or
    /// nonfinite vector, or one parallel to the normal, fails validation.
    pub fn with_local_x(mut self, local_x: [f64; 3]) -> Self {
        self.local_x = Some(local_x);
        self.cache = None;
        self
    }

    /// The user local x axis, if one was given.
    pub fn local_x(&self) -> Option<[f64; 3]> {
        self.local_x
    }

    /// The Gauss points' sections, in OpenSees' Gauss-point order.
    pub fn sections(&self) -> &[ShellSection; 3] {
        &self.sections
    }

    fn coords(&self, view: &View<'_>) -> [[f64; 3]; 3] {
        std::array::from_fn(|i| view.get(self.nodes[i]).coords)
    }

    fn compute_cache(&self, view: &View<'_>) -> Result<Cache, &'static str> {
        let shear = self
            .sections
            .iter()
            .map(|s| s.tangent()[(2, 2)])
            .sum::<f64>()
            / 3.0;
        geometry(
            &self.coords(view),
            self.sections[0].thickness(),
            self.local_x,
            self.integration,
            DRILL_SCALE * shear,
        )
    }

    fn cache_or_compute(&self, view: &View<'_>) -> Arc<Cache> {
        self.cache.clone().unwrap_or_else(|| {
            Arc::new(
                self.compute_cache(view)
                    .expect("unvalidated ShellT3 geometry"),
            )
        })
    }

    pub(super) fn dof_mask(&self) -> DofMask {
        DofMask::all(SPATIAL_NDF)
    }

    pub(super) fn validate(&self, view: &View<'_>) -> Result<(), &'static str> {
        self.sections[0].validate().map_err(|e| e.message())?;
        let (_, x) = local_frame(&self.coords(view), self.local_x)?;
        validate_triangle(&[[x[0][0], x[1][0]], [x[0][1], x[1][1]], [x[0][2], x[1][2]]])
    }

    pub(super) fn prepare(&mut self, view: &View<'_>) {
        self.cache = self.compute_cache(view).ok().map(Arc::new);
    }

    fn displacement(&self, view: &View<'_>) -> Vec18 {
        Vec18::from_fn(|a, _| view.get(self.nodes[a / 6]).displacement[a % 6])
    }

    pub(super) fn assemble_tangent<S: TangentSink<Node3Id>>(&self, view: &View<'_>, sink: &mut S) {
        let cache = self.cache_or_compute(view);
        let u = self.displacement(view);
        let mut k = Mat18::zeros();
        let mut r = Vec18::zeros();
        for ((b, section), &dvol) in cache.b.iter().zip(&self.sections).zip(&cache.weights) {
            if dvol == 0.0 {
                continue;
            }
            let (stress, d) = section.trial_resultant(&(b * u));
            let bf = force_rows(b);
            if S::TANGENT {
                k += dvol * bf.transpose() * d * b;
            }
            r += dvol * bf.transpose() * stress;
        }
        if let Some(drill) = &cache.drill {
            let kd = drill.stiffness();
            k += kd;
            r += kd * u;
        }
        sink.add(&dofs(&self.nodes), &k, &r);
    }

    pub(super) fn assemble_mass<S: VectorSink<Node3Id>>(&self, view: &View<'_>, sink: &mut S) {
        let share = self.cache_or_compute(view).area / 3.0;
        let rho_h = self.sections[0].mass_per_area();
        let m = Vec18::from_fn(|a, _| if a % 6 < 3 { rho_h * share } else { 0.0 });
        sink.add(&dofs(&self.nodes), &m);
    }

    /// Equivalent nodal forces of `load` in global axes (body acceleration times `rho h`, pressure along `e3`):
    /// a third of the area to each node.
    pub(super) fn load_vector(&self, view: &View<'_>, load: &ElementLoad3) -> Vec18 {
        let cache = self.cache_or_compute(view);
        let share = cache.area / 3.0;
        let rho_h = self.sections[0].rho_h();
        let normal = cache.axes[2];
        Vec18::from_fn(|a, _| {
            let slot = a % 6;
            if slot < 3 {
                share * (rho_h * load.body[slot] + load.pressure * normal[slot])
            } else {
                0.0
            }
        })
    }

    pub(super) fn assemble_load<S: VectorSink<Node3Id>>(
        &self,
        view: &View<'_>,
        load: &ElementLoad3,
        sink: &mut S,
    ) {
        sink.add(&dofs(&self.nodes), &self.load_vector(view, load));
    }

    pub(super) fn commit(&mut self, view: &View<'_>) {
        let cache = self.cache_or_compute(view);
        let u = self.displacement(view);
        for (section, b) in self.sections.iter_mut().zip(&cache.b) {
            let strain: ShellVector = b * u;
            *section = section.commit(&strain);
        }
    }

    /// The element's resisting force in global axes (18).
    pub(super) fn local_force(&self, view: &View<'_>) -> ElementForce {
        let cache = self.cache_or_compute(view);
        let u = self.displacement(view);
        let mut r = Vec18::zeros();
        for ((b, section), &dvol) in cache.b.iter().zip(&self.sections).zip(&cache.weights) {
            let (stress, _) = section.trial_resultant(&(b * u));
            r += dvol * force_rows(b).transpose() * stress;
        }
        if let Some(drill) = &cache.drill {
            r += drill.stiffness() * u;
        }
        r.into()
    }

    /// Generalized strain and resultants at each Gauss point (local axes, section ordering).
    pub(super) fn shell_responses(&self, view: &View<'_>) -> Vec<ShellResponse> {
        let cache = self.cache_or_compute(view);
        let u = self.displacement(view);
        cache
            .b
            .iter()
            .zip(&self.sections)
            .map(|(b, section)| {
                let strain = b * u;
                ShellResponse {
                    strain: strain.into(),
                    resultant: section.trial_resultant(&strain).0.into(),
                }
            })
            .collect()
    }
}
