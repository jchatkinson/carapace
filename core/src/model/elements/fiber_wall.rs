//! `FiberWall`: a four-node shear-wall panel in the style of Perform-3D's shear wall element: fiber in plane (vertical axial
//! force and in-plane bending), elastic in shear, elastic along the panel (horizontal axial), elastic out of plane, and with no
//! in-plane rotation at its nodes (frames that must be fixed to a wall are embedded in it). Plan: PySees
//! `docs/perform3d-import-plan.md` §4.
//!
//! Nodes are in Perform's order: `I`, `J` along the bottom edge, `K` above `I`, `L` above `J`. The panel is a rectangle (checked
//! by `validate`). Local axes: `e1` along the panel (`I` to `J`), `e2` up (`I` to `K`), `e3 = e1 x e2`. With `u` the
//! displacement along `e1`, `w` along `e2`, `h` the height and `b` the length:
//!
//! * Vertical strain, linear across the length and constant up the height: `eps(y) = (w_top(y) - w_bottom(y)) / h`, `y` from the
//!   panel centre toward `J`. The fiber section (`FiberSection`, strain `eps0 - y kappa`) gives `N` and `M`, and the virtual
//!   work is `h (N d eps0 + M d kappa)`.
//! * Shear strain, constant: `gamma = (u_top - u_bottom) / h + mean dw/dy`, zero under a rigid rotation; stiffness `G t_s b h`.
//! * Horizontal strain on each edge, `(u_J - u_I) / b` and `(u_L - u_K) / b`, varying linearly up the height; stiffness
//!   `E_t t_t b h`. Taking it per edge rather than as one average leaves no zero-energy in-plane mode.
//! * Out of plane: a MITC4 plate (`Shell4`) with the given bending thickness, modulus and Poisson ratio, its twisting stiffness
//!   scaled by `(t_torsion / t_bending)^3`, and no membrane (so no drilling penalty either).
//! * A token rotational spring about `e3` at each node, `1e-6 G t_s b h` on the node's rotation less the panel's in-plane
//!   rotation, so a node only walls frame into is not singular.
//! * P-delta (optional): the panel's axial force acting on the relative lateral displacement of its top and bottom edges, along
//!   `e1` and `e3` (`N / h`, leaning-column form).
//!
//! The panel has no mass of its own (Perform lumps a model's mass to its nodes).

use nalgebra::{SMatrix, SVector, Vector3};

use super::{DofMask, DofRef, ElementForce, NodeView, Shell4, TangentSink, VectorSink};
use crate::model::{
    FiberSection, Node3Id, ShellModifiers, ShellSection, SPATIAL_NDF, SPATIAL_NDIM,
};

type View<'a> = NodeView<'a, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>;
type Vec24 = SVector<f64, 24>;
type Mat24 = SMatrix<f64, 24, 24>;

/// Out-of-plane properties: bending thickness and modulus, torsion thickness, Poisson ratio.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallOutOfPlane {
    pub bending_thickness: f64,
    pub e: f64,
    pub torsion_thickness: f64,
    pub nu: f64,
}

#[derive(Debug, Clone)]
pub struct FiberWall {
    /// `I`, `J` (bottom edge), `K` (above `I`), `L` (above `J`).
    pub nodes: [Node3Id; 4],
    section: FiberSection,
    /// Shear modulus times shear thickness.
    pub shear_stiffness: f64,
    /// Horizontal modulus times transverse thickness.
    pub transverse_stiffness: f64,
    pub out_of_plane: WallOutOfPlane,
    pub p_delta: bool,
    plate: Shell4,
    cache: Option<Geometry>,
}

/// Geometry-only quantities: the frame, size and strain-displacement rows.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Geometry {
    axes: [Vector3<f64>; 3],
    height: f64,
    length: f64,
    eps0: Vec24,
    /// Curvature in the section's convention (`eps = eps0 - y kappa`).
    kappa: Vec24,
    gamma: Vec24,
    eps_bottom: Vec24,
    eps_top: Vec24,
    /// Relative lateral displacement of the top edge over the bottom edge along `e1` and `e3`.
    sway: [Vec24; 2],
    /// In-plane rotation about `e3` at each node.
    drill: [Vec24; 4],
}

/// What makes a wall panel unusable.
const NOT_RECTANGLE: &str =
    "fiber wall panel must be a rectangle with I, J along the bottom and K, L above them";

impl FiberWall {
    pub fn new(
        nodes: [Node3Id; 4],
        section: FiberSection,
        shear_stiffness: f64,
        transverse_stiffness: f64,
        out_of_plane: WallOutOfPlane,
    ) -> Self {
        let o = out_of_plane;
        let plate_section = ShellSection::ElasticMembranePlate {
            e: o.e,
            nu: o.nu,
            h: o.bending_thickness,
            rho: 0.0,
            modifiers: ShellModifiers {
                f11: 0.0,
                f22: 0.0,
                f12: 0.0,
                m11: 1.0,
                m22: 1.0,
                m12: (o.torsion_thickness / o.bending_thickness).powi(3),
                v13: 1.0,
                v23: 1.0,
            },
            mass_rho: 0.0,
        };
        let [i, j, k, l] = nodes;
        FiberWall {
            nodes,
            section,
            shear_stiffness,
            transverse_stiffness,
            out_of_plane,
            p_delta: false,
            plate: Shell4::new([i, j, l, k], plate_section),
            cache: None,
        }
    }

    pub fn with_p_delta(mut self, p_delta: bool) -> Self {
        self.p_delta = p_delta;
        self
    }

    pub fn section(&self) -> &FiberSection {
        &self.section
    }

    fn coords(&self, view: &View<'_>) -> [Vector3<f64>; 4] {
        std::array::from_fn(|n| Vector3::from(view.get(self.nodes[n]).coords))
    }

    fn geometry(&self, view: &View<'_>) -> Result<Geometry, &'static str> {
        let [xi, xj, xk, xl] = self.coords(view);
        let along = xj - xi;
        let length = along.norm();
        let up = xk - xi;
        let height = up.norm();
        if !(length > 0.0 && height > 0.0) {
            return Err(NOT_RECTANGLE);
        }
        let tol = 1e-6 * length.max(height);
        // A rectangle: K - I == L - J, and the sides square.
        if (xl - xj - up).norm() > tol || along.dot(&up).abs() > tol * length.max(height) {
            return Err(NOT_RECTANGLE);
        }
        let e1 = along / length;
        let e2 = up / height;
        let e3 = e1.cross(&e2);
        let (h, b) = (height, length);
        // Row helpers: `u` (along e1) and `w` (along e2) of node n, weighted.
        let row = |terms: &[(usize, &Vector3<f64>, f64)]| {
            let mut v = Vec24::zeros();
            for &(n, axis, c) in terms {
                for k in 0..3 {
                    v[6 * n + k] += c * axis[k];
                }
            }
            v
        };
        let (i, j, k, l) = (0, 1, 2, 3);
        let eps0 = row(&[
            (k, &e2, 0.5 / h),
            (l, &e2, 0.5 / h),
            (i, &e2, -0.5 / h),
            (j, &e2, -0.5 / h),
        ]);
        // eps(y) = eps0 + c y with c = ((wL - wJ) - (wK - wI)) / (b h); the section's kappa is -c.
        let c = 1.0 / (b * h);
        let kappa = row(&[(l, &e2, -c), (j, &e2, c), (k, &e2, c), (i, &e2, -c)]);
        let gamma = row(&[
            (k, &e1, 0.5 / h),
            (l, &e1, 0.5 / h),
            (i, &e1, -0.5 / h),
            (j, &e1, -0.5 / h),
            (j, &e2, 0.5 / b),
            (i, &e2, -0.5 / b),
            (l, &e2, 0.5 / b),
            (k, &e2, -0.5 / b),
        ]);
        let eps_bottom = row(&[(j, &e1, 1.0 / b), (i, &e1, -1.0 / b)]);
        let eps_top = row(&[(l, &e1, 1.0 / b), (k, &e1, -1.0 / b)]);
        let sway = [&e1, &e3].map(|a| row(&[(k, a, 0.5), (l, a, 0.5), (i, a, -0.5), (j, a, -0.5)]));
        // The panel's in-plane rotation about e3: half of (mean dw/dy - du/dz); a node's drilling strain is its rotation less it.
        let omega = row(&[
            (j, &e2, 0.5 / b),
            (i, &e2, -0.5 / b),
            (l, &e2, 0.5 / b),
            (k, &e2, -0.5 / b),
            (k, &e1, -0.5 / h),
            (l, &e1, -0.5 / h),
            (i, &e1, 0.5 / h),
            (j, &e1, 0.5 / h),
        ]) * 0.5;
        let drill = std::array::from_fn(|n| {
            let mut v = -omega;
            for q in 0..3 {
                v[6 * n + 3 + q] += e3[q];
            }
            v
        });
        Ok(Geometry {
            axes: [e1, e2, e3],
            height,
            length,
            eps0,
            kappa,
            gamma,
            eps_bottom,
            eps_top,
            sway,
            drill,
        })
    }

    fn cached(&self, view: &View<'_>) -> Geometry {
        self.cache
            .unwrap_or_else(|| self.geometry(view).expect("unvalidated FiberWall geometry"))
    }

    pub(super) fn dof_mask(&self) -> DofMask {
        DofMask::all(SPATIAL_NDF)
    }

    pub(super) fn validate(&self, view: &View<'_>) -> Result<(), &'static str> {
        let o = self.out_of_plane;
        if !(self.shear_stiffness > 0.0 && self.shear_stiffness.is_finite()) {
            return Err("fiber wall shear stiffness must be positive");
        }
        if !(self.transverse_stiffness > 0.0 && self.transverse_stiffness.is_finite()) {
            return Err("fiber wall transverse stiffness must be positive");
        }
        if !(o.e > 0.0
            && o.bending_thickness > 0.0
            && o.torsion_thickness > 0.0
            && o.nu > -1.0
            && o.nu < 0.5)
        {
            return Err(
                "fiber wall out-of-plane properties must be positive (Poisson ratio in (-1, 0.5))",
            );
        }
        if self.section.total_area() <= 0.0 {
            return Err("fiber wall section has no fibers");
        }
        self.geometry(view)?;
        self.plate.validate_geometry(view)
    }

    pub(super) fn prepare(&mut self, view: &View<'_>) {
        self.cache = self.geometry(view).ok();
        self.plate.prepare(view);
    }

    fn displacement(&self, view: &View<'_>) -> Vec24 {
        Vec24::from_fn(|a, _| view.get(self.nodes[a / 6]).displacement[a % 6])
    }

    /// `(eps0, kappa)` of the fiber section at the current displacement.
    fn section_strain(&self, g: &Geometry, u: &Vec24) -> (f64, f64) {
        (g.eps0.dot(u), g.kappa.dot(u))
    }

    fn drill_stiffness(&self, g: &Geometry) -> f64 {
        1e-6 * self.shear_stiffness * g.length * g.height
    }

    /// The in-plane tangent and resistance (fibers, shear, horizontal, drilling, P-delta).
    fn in_plane(&self, g: &Geometry, u: &Vec24) -> (Mat24, Vec24) {
        let (h, b) = (g.height, g.length);
        let (eps0, kappa) = self.section_strain(g, u);
        let (n, m, ks) = self.section.trial(eps0, kappa);
        let rows = [&g.eps0, &g.kappa];
        let mut k = Mat24::zeros();
        for (a, ra) in rows.iter().enumerate() {
            for (c, rc) in rows.iter().enumerate() {
                k += h * ks[a][c] * (*ra * rc.transpose());
            }
        }
        let mut r = h * (g.eps0 * n + g.kappa * m);

        let gs = self.shear_stiffness * b * h;
        let gamma = g.gamma.dot(u);
        k += gs * g.gamma * g.gamma.transpose();
        r += gs * gamma * g.gamma;

        let es = self.transverse_stiffness * b * h;
        let (eb, et) = (g.eps_bottom.dot(u), g.eps_top.dot(u));
        let (rb, rt) = (&g.eps_bottom, &g.eps_top);
        k += es
            * ((rb * rb.transpose() + rt * rt.transpose()) / 3.0
                + (rb * rt.transpose() + rt * rb.transpose()) / 6.0);
        r += es * (rb * (eb / 3.0 + et / 6.0) + rt * (eb / 6.0 + et / 3.0));

        let kd = self.drill_stiffness(g);
        for d in &g.drill {
            k += kd * d * d.transpose();
            r += kd * d.dot(u) * d;
        }

        if self.p_delta {
            for s in &g.sway {
                k += (n / h) * s * s.transpose();
                r += (n / h) * s.dot(u) * s;
            }
        }
        (k, r)
    }

    pub(super) fn assemble_tangent<S: TangentSink<Node3Id>>(&self, view: &View<'_>, sink: &mut S) {
        let g = self.cached(view);
        let u = self.displacement(view);
        let (k, r) = self.in_plane(&g, &u);
        sink.add(&dofs(&self.nodes), &k, &r);
        self.plate.assemble_tangent(view, sink);
    }

    pub(super) fn assemble_mass<S: VectorSink<Node3Id>>(&self, _view: &View<'_>, _sink: &mut S) {}

    pub(super) fn commit(&mut self, view: &View<'_>) {
        let g = self.cached(view);
        let u = self.displacement(view);
        let (eps0, kappa) = self.section_strain(&g, &u);
        self.section.commit(eps0, kappa);
    }

    /// Width of `local_force`: the 24 nodal forces (global axes, `I J K L` order), then the panel's axial force, in-plane
    /// moment, shear force and horizontal axial force per unit height on the bottom and top edges.
    pub const LOCAL_FORCE_WIDTH: usize = 29;

    pub(super) fn local_force(&self, view: &View<'_>) -> ElementForce {
        let g = self.cached(view);
        let u = self.displacement(view);
        let (_, mut r) = self.in_plane(&g, &u);
        let plate = self.plate.local_force(view);
        // The plate's nodes are I J L K.
        for (p, n) in [0, 1, 3, 2].into_iter().enumerate() {
            for q in 0..6 {
                r[6 * n + q] += plate.as_slice()[6 * p + q];
            }
        }
        let (eps0, kappa) = self.section_strain(&g, &u);
        let (n, m, _) = self.section.trial(eps0, kappa);
        let v = self.shear_stiffness * g.length * g.gamma.dot(&u);
        let ex = |row: &Vec24| self.transverse_stiffness * row.dot(&u);
        let mut out: Vec<f64> = r.iter().copied().collect();
        out.extend([n, m, v, ex(&g.eps_bottom), ex(&g.eps_top)]);
        ElementForce::from_vec(out)
    }

    /// The fibers' `(strain, stress)` at the current state, as the panel's one section.
    pub(super) fn fiber_responses(&self, view: &View<'_>) -> Vec<Vec<(f64, f64)>> {
        let g = self.cached(view);
        let (eps0, kappa) = self.section_strain(&g, &self.displacement(view));
        vec![self.section.fiber_responses(eps0, kappa)]
    }

    /// Local axes `e1` (along), `e2` (up), `e3` (normal), height and length.
    pub fn frame(&self, view: &View<'_>) -> Result<([[f64; 3]; 3], f64, f64), &'static str> {
        let g = self.geometry(view)?;
        Ok((g.axes.map(|a| [a.x, a.y, a.z]), g.height, g.length))
    }
}

fn dofs(nodes: &[Node3Id; 4]) -> [DofRef<Node3Id>; 24] {
    std::array::from_fn(|a| (nodes[a / 6], (a % 6) as u8))
}
