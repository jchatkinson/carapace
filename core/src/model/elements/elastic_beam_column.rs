use crate::model::ElementLoad;
use nalgebra::{SMatrix, SVector};

use super::super::transform::Corotational2d;
use super::super::{GeomTransf, GeomTransf3, Node, Node3, Node3Id, NodeId};
use super::joint_offset::JointOffsets;
use super::truss::{SpatialElementMatrix, SpatialElementVector};

/// Statically condenses the local dofs `dofs` out of `k` (and of the equivalent nodal load `f`, when given): their
/// rows and columns become zero and the rest carry their effect, `K_c = K_rr - K_rx K_xx^-1 K_xr`,
/// `f_c = f_r - K_rx K_xx^-1 f_x`, one dof at a time. A released end moment (OpenSees `-release`) is such a dof: the
/// member end turns freely of its node, so the moment there is zero.
fn condense<const N: usize>(
    k: &SMatrix<f64, N, N>,
    mut f: Option<&mut SVector<f64, N>>,
    dofs: &[usize],
) -> SMatrix<f64, N, N> {
    let mut k = *k;
    for &x in dofs {
        let kxx = k[(x, x)];
        if kxx == 0.0 {
            continue;
        }
        let col = k.column(x).into_owned();
        if let Some(f) = f.as_deref_mut() {
            let fx = f[x];
            *f -= col * (fx / kxx);
            f[x] = 0.0;
        }
        k -= col * col.transpose() / kxx;
        k.row_mut(x).fill(0.0);
        k.column_mut(x).fill(0.0);
    }
    k
}

/// The released local dofs of an OpenSees release code (`0` none, `1` end i, `2` end j, `3` both) for the rotation at
/// local index `at_i` of end i (end j's is `at_i + per_node`).
fn released(code: u8, at_i: usize, per_node: usize, out: &mut Vec<usize>) {
    if code & 1 != 0 {
        out.push(at_i);
    }
    if code & 2 != 0 {
        out.push(at_i + per_node);
    }
}

/// Timoshenko shear deformation on an elastic beam-column, as OpenSees' `ElasticTimoshenkoBeam2d` / `3d`: shear modulus
/// `g` (the 2D beam has none of its own; the 3D one uses its `g`), shear areas `avy` (shear along local y, bending about
/// z) and `avz` (along local z, 3D only), and `geom_nonlinear` (OpenSees `-geomNonlinear`). With it the element follows
/// OpenSees' formulation: `phi = 12 E I / (L^2 G Av)` softens each bending block, the geometric stiffness is the
/// shear-flexible consistent one, applied only with `geom_nonlinear` (OpenSees' element ignores whether its
/// transformation is `PDelta` or `Corotational` and always uses linear geometry).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShearDeformation {
    pub g: f64,
    pub avy: f64,
    pub avz: f64,
    pub geom_nonlinear: bool,
}

/// The Timoshenko bending block for one plane, in `[v1, r1, v2, r2]` order with `r = +dv/dx` (local z bending;
/// the local-y block flips the off-diagonal signs). `phi = 0` is the Euler-Bernoulli block.
fn timoshenko_block(ei: f64, l: f64, phi: f64) -> [[f64; 4]; 4] {
    let a = ei / (l * l * l * (1.0 + phi));
    let (k11, k12, k22, k24) = (
        12.0 * a,
        6.0 * a * l,
        a * l * l * (4.0 + phi),
        a * l * l * (2.0 - phi),
    );
    #[rustfmt::skip]
    let b = [
        [ k11,  k12, -k11,  k12],
        [ k12,  k22, -k12,  k24],
        [-k11, -k12,  k11, -k12],
        [ k12,  k24, -k12,  k22],
    ];
    b
}

/// OpenSees' shear-flexible geometric stiffness block per unit axial force (same order and sign rule as
/// `timoshenko_block`); `phi = 0` gives the standard consistent block.
fn timoshenko_geometric_block(l: f64, phi: f64) -> [[f64; 4]; 4] {
    let b = 1.0 / (30.0 * l * (1.0 + phi).powi(2));
    let k11 = b * (30.0 * phi * phi + 60.0 * phi + 36.0);
    let k22 = b * l * l * (2.5 * phi * phi + 5.0 * phi + 4.0);
    let k24 = -b * l * l * (2.5 * phi * phi + 5.0 * phi + 1.0);
    let k12 = b * l * 3.0;
    #[rustfmt::skip]
    let m = [
        [ k11,  k12, -k11,  k12],
        [ k12,  k22, -k12,  k24],
        [-k11, -k12,  k11, -k12],
        [ k12,  k24, -k12,  k22],
    ];
    m
}

/// Writes a plane's 4×4 block into `k` at `dofs`, flipping the off-diagonal (translation-rotation) terms for the
/// local-y plane, where `ry = -dw/dx`.
fn put_block<const N: usize>(
    k: &mut SMatrix<f64, N, N>,
    dofs: [usize; 4],
    block: [[f64; 4]; 4],
    scale: f64,
    flip: bool,
) {
    for (bi, &gi) in dofs.iter().enumerate() {
        for (bj, &gj) in dofs.iter().enumerate() {
            let sign = if flip && (bi % 2 != bj % 2) {
                -1.0
            } else {
                1.0
            };
            k[(gi, gj)] = scale * sign * block[bi][bj];
        }
    }
}

/// Turns one plane's Euler-Bernoulli equivalent nodal loads `[v_i, r_i, v_j, r_j]` (at `dofs`) into the
/// shear-flexible member's, exactly, for any transverse load. Force method on the simply supported member: the
/// load's end rotations there have no shear part (the shear's virtual work against the constant unit-moment shear
/// is `∫V dx / (L G Av) = (M(L) - M(0)) / (L G Av) = 0`), and only the redundants' flexibility changes. Equal and
/// opposite end moments (constant internal moment, no shear) keep their bending flexibility; equal end moments
/// (linear internal moment, constant shear) gain shear flexibility, `L (1 + φ) / 6EI` against `L / 6EI`, so that
/// part is divided by `1 + φ` and the end shears follow from moment equilibrium. A uniform load has no equal part
/// and is unchanged; a triangle's end moments move toward each other. `flip` for the local-y plane (`ry = -dw/dx`).
fn shear_flexible_load<const N: usize>(
    f: &mut SVector<f64, N>,
    [vi, ri, vj, rj]: [usize; 4],
    l: f64,
    phi: f64,
    flip: bool,
) {
    if phi == 0.0 {
        return;
    }
    let s = if flip { -1.0 } else { 1.0 };
    let equal = s * (f[ri] + f[rj]) / 2.0;
    let change = equal * (1.0 / (1.0 + phi) - 1.0);
    f[ri] += s * change;
    f[rj] += s * change;
    f[vi] += 2.0 * change / l;
    f[vj] -= 2.0 * change / l;
}

/// A 2-node, prismatic, linear-elastic 2D beam-column (Euler-Bernoulli, no
/// shear deformation): closed-form stiffness, no iteration — unlike
/// `Truss`/`ZeroLength`, there's no `Material` dispatch here, since the
/// element's response is fully determined by `e`/`a`/`iz` with no nonlinear
/// stress-strain law to evaluate.
#[derive(Debug, Clone)]
pub struct ElasticBeamColumn {
    pub node_i: NodeId,
    pub node_j: NodeId,
    pub e: f64,
    pub a: f64,
    pub iz: f64,
    pub transform: GeomTransf,
    /// Mass per unit volume. Zero (the default) means massless — existing
    /// models are unaffected unless they opt in via `with_density`.
    pub density: f64,
    /// OpenSees `-release` code: `0` none, `1` moment released at end i, `2` at end j, `3` both.
    pub release: u8,
    /// Rigid end offsets (`-jntOffset`), applied by the element dispatch.
    pub joint_offsets: Option<JointOffsets<2>>,
    /// Timoshenko shear deformation (OpenSees `ElasticTimoshenkoBeam2d`); `None` is Euler-Bernoulli.
    pub shear: Option<ShearDeformation>,
}

impl ElasticBeamColumn {
    pub fn new(
        node_i: NodeId,
        node_j: NodeId,
        e: f64,
        a: f64,
        iz: f64,
        transform: GeomTransf,
    ) -> Self {
        ElasticBeamColumn {
            node_i,
            node_j,
            e,
            a,
            iz,
            transform,
            density: 0.0,
            release: 0,
            joint_offsets: None,
            shear: None,
        }
    }

    pub fn with_shear(mut self, shear: Option<ShearDeformation>) -> Self {
        self.shear = shear;
        self
    }

    /// Whether the element uses the Corotational path: never with shear deformation (OpenSees' Timoshenko beam has none).
    fn corotational(&self) -> bool {
        self.shear.is_none() && self.transform == GeomTransf::Corotational
    }

    /// Whether the geometric stiffness applies: `PDelta`, or `geom_nonlinear` for a Timoshenko beam.
    fn p_delta(&self) -> bool {
        match self.shear {
            Some(s) => s.geom_nonlinear,
            None => self.transform == GeomTransf::PDelta,
        }
    }

    /// `12 E Iz / (L^2 G Avy)`, zero without shear deformation.
    fn phi(&self, l: f64) -> f64 {
        self.shear
            .map_or(0.0, |s| 12.0 * self.e * self.iz / (l * l * s.g * s.avy))
    }

    pub fn with_density(mut self, density: f64) -> Self {
        self.density = density;
        self
    }

    pub fn with_release(mut self, release: u8) -> Self {
        self.release = release;
        self
    }

    pub fn with_joint_offsets(mut self, offsets: Option<JointOffsets<2>>) -> Self {
        self.joint_offsets = offsets;
        self
    }

    /// The released local dofs: the end rotations `[2, 5]` named by `release`.
    fn released(&self) -> Vec<usize> {
        let mut out = Vec::new();
        released(self.release, 2, 3, &mut out);
        out
    }

    /// The Corotational basic stiffness `[N, M_i, M_j]`, its released end moments condensed out.
    fn basic_stiffness(&self, l: f64) -> SMatrix<f64, 3, 3> {
        let ea_l = self.e * self.a / l;
        let eiz_l = self.e * self.iz / l;
        #[rustfmt::skip]
        let k = SMatrix::<f64, 3, 3>::new(ea_l, 0.0, 0.0, 0.0, 4.0 * eiz_l, 2.0 * eiz_l, 0.0, 2.0 * eiz_l, 4.0 * eiz_l);
        let mut dofs = Vec::new();
        released(self.release, 1, 1, &mut dofs);
        condense(&k, None, &dofs)
    }

    /// A local equivalent nodal load with the released end moments condensed out (end forces of a member pinned there).
    fn condensed_load(&self, length: f64, mut f: SVector<f64, 6>) -> SVector<f64, 6> {
        if self.release != 0 {
            condense(
                &self.local_elastic_stiffness(length),
                Some(&mut f),
                &self.released(),
            );
        }
        f
    }

    fn geometry(&self, node_i: &Node, node_j: &Node) -> (f64, f64, f64) {
        let dx = node_j.coords[0] - node_i.coords[0];
        let dy = node_j.coords[1] - node_i.coords[1];
        let length = (dx * dx + dy * dy).sqrt();
        (length, dx / length, dy / length)
    }

    /// Local-DOF-order `[u1, v1, θ1, u2, v2, θ2]` elastic stiffness —
    /// standard Euler-Bernoulli prismatic beam (Przemieniecki / Cook §2).
    fn local_elastic_stiffness(&self, length: f64) -> SMatrix<f64, 6, 6> {
        let (e, a, i) = (self.e, self.a, self.iz);
        let l = length;
        let ea_l = e * a / l;
        let ei = e * i;

        #[rustfmt::skip]
        let k = SMatrix::<f64, 6, 6>::from_row_slice(&[
             ea_l,             0.0,             0.0,  -ea_l,             0.0,             0.0,
              0.0,  12.0*ei/l.powi(3),  6.0*ei/l.powi(2),   0.0, -12.0*ei/l.powi(3),  6.0*ei/l.powi(2),
              0.0,   6.0*ei/l.powi(2),      4.0*ei/l,       0.0,  -6.0*ei/l.powi(2),      2.0*ei/l,
            -ea_l,             0.0,             0.0,   ea_l,             0.0,             0.0,
              0.0, -12.0*ei/l.powi(3), -6.0*ei/l.powi(2),   0.0,  12.0*ei/l.powi(3), -6.0*ei/l.powi(2),
              0.0,   6.0*ei/l.powi(2),      2.0*ei/l,       0.0,  -6.0*ei/l.powi(2),      4.0*ei/l,
        ]);
        let mut k = k;
        if self.shear.is_some() {
            put_block(
                &mut k,
                [1, 2, 4, 5],
                timoshenko_block(ei, l, self.phi(l)),
                1.0,
                false,
            );
        }
        k
    }

    /// First-order geometric-stiffness matrix for the axial force `p` (tension
    /// positive) used by `GeomTransf::PDelta`: the standard consistent matrix
    /// (e.g. Przemieniecki §2), *not* a full corotational update. See
    /// `local_response` for how it enters the resisting force and the tangent.
    fn geometric_stiffness(&self, p: f64, length: f64) -> SMatrix<f64, 6, 6> {
        let l = length;
        let mut kg = SMatrix::<f64, 6, 6>::zeros();
        if self.shear.is_some() {
            put_block(
                &mut kg,
                [1, 2, 4, 5],
                timoshenko_geometric_block(l, self.phi(l)),
                p,
                false,
            );
            return kg;
        }
        #[rustfmt::skip]
        let block = [
            [ 6.0/5.0,       l/10.0,      -6.0/5.0,       l/10.0],
            [   l/10.0,  2.0*l*l/15.0,      -l/10.0,   -l*l/30.0],
            [-6.0/5.0,      -l/10.0,       6.0/5.0,      -l/10.0],
            [   l/10.0,    -l*l/30.0,      -l/10.0,  2.0*l*l/15.0],
        ];
        let indices = [1, 2, 4, 5];
        for (bi, &gi) in indices.iter().enumerate() {
            for (bj, &gj) in indices.iter().enumerate() {
                kg[(gi, gj)] = (p / l) * block[bi][bj];
            }
        }
        kg
    }

    /// Local resisting force and tangent for `Linear`/`PDelta` (`Corotational` is handled apart). For
    /// `PDelta` the force is `(K + Kg(N)) d` with `N` the elastic axial force, so a converged Newton
    /// solution contains the P-Delta effect; the tangent is `K + Kg(N)` at that `N`, ignoring how `N`
    /// itself changes with `d` (a quasi-Newton tangent, since `N` couples to `d` only through the axial
    /// stiffness). A beam with no axial force reduces exactly to `Linear`.
    fn local_response(
        &self,
        k_local: &SMatrix<f64, 6, 6>,
        d_local: &SVector<f64, 6>,
        length: f64,
    ) -> (SVector<f64, 6>, SMatrix<f64, 6, 6>) {
        if self.release != 0 {
            // Axial force is independent of the end rotations, so `N` is the same before condensing.
            let mut k = *k_local;
            if self.p_delta() {
                k += self.geometric_stiffness((k_local * d_local)[3], length);
            }
            let k = condense(&k, None, &self.released());
            return (k * d_local, k);
        }
        let mut resistance = k_local * d_local;
        if !self.p_delta() {
            return (resistance, *k_local);
        }
        let kg = self.geometric_stiffness(resistance[3], length); // tension-positive axial force at node j
        resistance += kg * d_local;
        (resistance, k_local + kg)
    }

    /// Block-diagonal rotation from global to local DOFs: `d_local = T * d_global`.
    fn transformation(&self, cx: f64, cy: f64) -> SMatrix<f64, 6, 6> {
        #[rustfmt::skip]
        let block = SMatrix::<f64, 3, 3>::new(
             cx,  cy, 0.0,
            -cy,  cx, 0.0,
            0.0, 0.0, 1.0,
        );
        let mut t = SMatrix::<f64, 6, 6>::zeros();
        t.fixed_view_mut::<3, 3>(0, 0).copy_from(&block);
        t.fixed_view_mut::<3, 3>(3, 3).copy_from(&block);
        t
    }

    pub(super) fn form_tangent_and_resistance(
        &self,
        node_i: &Node,
        node_j: &Node,
    ) -> (SMatrix<f64, 6, 6>, SVector<f64, 6>) {
        if self.corotational() {
            let transform = Corotational2d::new(node_i, node_j);
            let k_basic = self.basic_stiffness(transform.initial_length());
            let q = k_basic * transform.basic_deformation();
            return (
                transform.global_tangent(&k_basic, &q),
                transform.global_resistance(&q),
            );
        }

        let (length, cx, cy) = self.geometry(node_i, node_j);
        let t = self.transformation(cx, cy);
        let k_local = self.local_elastic_stiffness(length);

        let d_global = SVector::<f64, 6>::from_row_slice(&[
            node_i.displacement[0],
            node_i.displacement[1],
            node_i.displacement[2],
            node_j.displacement[0],
            node_j.displacement[1],
            node_j.displacement[2],
        ]);
        let d_local = t * d_global;

        let (resistance_local, k_total_local) = self.local_response(&k_local, &d_local, length);
        let resistance = t.transpose() * resistance_local;
        let k = t.transpose() * k_total_local * t;

        (k, resistance)
    }

    /// Local nodal force — `resistance_local`/`Corotational2d::
    /// local_resistance`, the pre-transform value `form_tangent_and_
    /// resistance` already computes and discards, recomputed fresh here
    /// (stateless/elastic, so this is cheap and always exactly consistent
    /// with the current committed displacement — no cache to keep in
    /// sync).
    pub(super) fn local_force(&self, node_i: &Node, node_j: &Node) -> SVector<f64, 6> {
        if self.corotational() {
            let transform = Corotational2d::new(node_i, node_j);
            let k_basic = self.basic_stiffness(transform.initial_length());
            let q = k_basic * transform.basic_deformation();
            return transform.local_resistance(&q);
        }

        let (length, cx, cy) = self.geometry(node_i, node_j);
        let t = self.transformation(cx, cy);
        let k_local = self.local_elastic_stiffness(length);
        let d_global = SVector::<f64, 6>::from_row_slice(&[
            node_i.displacement[0],
            node_i.displacement[1],
            node_i.displacement[2],
            node_j.displacement[0],
            node_j.displacement[1],
            node_j.displacement[2],
        ]);
        self.local_response(&k_local, &(t * d_global), length).0
    }

    /// Equivalent nodal load (global coordinates) from a uniform local-axis
    /// load (`wx` axial, `wy` transverse in local +y; force/length) applied
    /// to this element by whichever `LoadPattern` is currently being
    /// assembled (`Domain::assemble_reference_load` passes the load in
    /// — a pattern-scoped load can't live on `Element`, same reasoning as
    /// `Node`'s load leaving `Node`), via consistent (virtual-work) Hermite
    /// cubic / linear-axial shape-function integration.
    pub(super) fn form_load_vector(
        &self,
        node_i: &Node,
        node_j: &Node,
        load: &ElementLoad,
    ) -> SVector<f64, 6> {
        if !load.has_beam() {
            return SVector::<f64, 6>::zeros();
        }
        if self.corotational() {
            let transform = Corotational2d::new(node_i, node_j);
            let l = transform.initial_length();
            return transform.global_to_local().transpose()
                * self.condensed_load(l, self.beam_load_local(l, load));
        }
        let (length, cx, cy) = self.geometry(node_i, node_j);
        let t = self.transformation(cx, cy);
        t.transpose() * self.condensed_load(length, self.beam_load_local(length, load))
    }

    /// `form_load_vector`'s equivalent nodal load in the element-local frame
    /// `local_force` reports in (the current chord frame for `Corotational`).
    pub(super) fn form_local_load_vector(
        &self,
        node_i: &Node,
        node_j: &Node,
        load: &ElementLoad,
    ) -> SVector<f64, 6> {
        if self.corotational() {
            let length = Corotational2d::new(node_i, node_j).initial_length();
            return self.condensed_load(length, self.beam_load_local(length, load));
        }
        let (length, _cx, _cy) = self.geometry(node_i, node_j);
        self.condensed_load(length, self.beam_load_local(length, load))
    }

    /// The uniform part plus the linear taper (zero at node i, `beam_taper` at node j).
    /// With shear deformation, the fixed-end forces of the shear-flexible member (`shear_flexible_load`).
    fn beam_load_local(&self, l: f64, load: &ElementLoad) -> SVector<f64, 6> {
        let [wx, wy] = load.beam_uniform;
        let [dwx, dwy] = load.beam_taper;
        let mut f = super::uniform_load::planar_local(l, wx, wy)
            + super::uniform_load::planar_local_taper(l, dwx, dwy);
        shear_flexible_load(&mut f, [1, 2, 4, 5], l, self.phi(l), false);
        f
    }

    /// Lumped mass: half the element's total mass (`density * a * length`)
    /// at each node's translational DOFs, zero rotational contribution —
    /// the simplest standard lumped-mass model;
    /// a consistent (non-diagonal) mass matrix or a nonzero rotational
    /// lumped inertia is a further refinement, not built until needed.
    pub(super) fn form_mass(&self, node_i: &Node, node_j: &Node) -> SVector<f64, 6> {
        let (length, _cx, _cy) = self.geometry(node_i, node_j);
        let half = self.density * self.a * length / 2.0;
        SVector::<f64, 6>::from_column_slice(&[half, half, 0.0, half, half, 0.0])
    }
}

/// `ElasticBeamColumn`'s spatial counterpart: a 2-node, prismatic,
/// linear-elastic 3D Euler-Bernoulli beam-column (`E, G, A, J, Iy, Iz`),
/// closed-form, `GeomTransf3::Linear3` only — see this struct's
/// module-level context for why 3D P-Delta isn't implemented yet: it needs
/// force/tangent recovery already consistent in the linear case first.
///
/// Local DOF order per node `[u, v, w, rx, ry, rz]` (axial, then bending
/// about local z causing local-y displacement `v`/`rz`, then bending about
/// local y causing local-z displacement `w`/`ry`, torsion `rx`) — matches
/// `SpatialDof`'s `[Ux, Uy, Uz, Rx, Ry, Rz]` order exactly, so no per-node
/// DOF reordering is needed between local and global, only `transform`'s
/// rotation. Verified against Xara/OpenSees's `ElasticBeam3d` (basic-
/// stiffness terms, local DOF order).
#[derive(Debug, Clone)]
pub struct ElasticBeamColumn3 {
    pub node_i: Node3Id,
    pub node_j: Node3Id,
    pub e: f64,
    pub g: f64,
    pub a: f64,
    /// Torsion constant (St. Venant), not a polar moment of inertia for
    /// non-circular sections.
    pub j: f64,
    /// Second moment of area about local y — governs bending that
    /// displaces local z (`w`/`ry`).
    pub iy: f64,
    /// Second moment of area about local z — governs bending that
    /// displaces local y (`v`/`rz`), the plane a 2D `ElasticBeamColumn`
    /// implicitly bends in.
    pub iz: f64,
    pub transform: GeomTransf3,
    /// Mass per unit volume; zero means massless.
    pub density: f64,
    /// OpenSees `-releasez` code (moment about local z, `0` none, `1` end i, `2` end j, `3` both).
    pub release_z: u8,
    /// OpenSees `-releasey` code (moment about local y).
    pub release_y: u8,
    /// Rigid end offsets (`-jntOffset`), applied by the element dispatch.
    pub joint_offsets: Option<JointOffsets<3>>,
    /// Timoshenko shear deformation (OpenSees `ElasticTimoshenkoBeam3d`; its `g` is unused, the element's own is);
    /// `None` is Euler-Bernoulli.
    pub shear: Option<ShearDeformation>,
}

impl ElasticBeamColumn3 {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        node_i: Node3Id,
        node_j: Node3Id,
        e: f64,
        g: f64,
        a: f64,
        j: f64,
        iy: f64,
        iz: f64,
        transform: GeomTransf3,
    ) -> Self {
        ElasticBeamColumn3 {
            node_i,
            node_j,
            e,
            g,
            a,
            j,
            iy,
            iz,
            transform,
            density: 0.0,
            release_z: 0,
            release_y: 0,
            joint_offsets: None,
            shear: None,
        }
    }

    pub fn with_shear(mut self, shear: Option<ShearDeformation>) -> Self {
        self.shear = shear;
        self
    }

    /// Whether the geometric stiffness applies: `PDelta3`, or `geom_nonlinear` for a Timoshenko beam.
    fn p_delta(&self) -> bool {
        match self.shear {
            Some(s) => s.geom_nonlinear,
            None => matches!(self.transform, GeomTransf3::PDelta3 { .. }),
        }
    }

    /// `(phi_y, phi_z)`: `12 E Iy / (L^2 G Avz)` and `12 E Iz / (L^2 G Avy)`, zero without shear deformation.
    fn phis(&self, l: f64) -> (f64, f64) {
        self.shear.map_or((0.0, 0.0), |s| {
            (
                12.0 * self.e * self.iy / (l * l * self.g * s.avz),
                12.0 * self.e * self.iz / (l * l * self.g * s.avy),
            )
        })
    }

    pub fn with_density(mut self, density: f64) -> Self {
        self.density = density;
        self
    }

    pub fn with_releases(mut self, release_z: u8, release_y: u8) -> Self {
        self.release_z = release_z;
        self.release_y = release_y;
        self
    }

    pub fn with_joint_offsets(mut self, offsets: Option<JointOffsets<3>>) -> Self {
        self.joint_offsets = offsets;
        self
    }

    /// The released local dofs: `rz` `[5, 11]` by `release_z`, `ry` `[4, 10]` by `release_y`.
    fn released(&self) -> Vec<usize> {
        let mut out = Vec::new();
        released(self.release_z, 5, 6, &mut out);
        released(self.release_y, 4, 6, &mut out);
        out
    }

    fn condensed_load(&self, length: f64, mut f: SpatialElementVector) -> SpatialElementVector {
        if self.release_z != 0 || self.release_y != 0 {
            condense(
                &self.local_elastic_stiffness(length),
                Some(&mut f),
                &self.released(),
            );
        }
        f
    }

    /// Local-DOF-order 3D Euler-Bernoulli stiffness (no shear deformation).
    /// Axial and torsion are simple 2×2 blocks; the two bending planes are
    /// each the same 2D beam 4×4 block `ElasticBeamColumn::local_elastic_
    /// stiffness` uses, keyed to `[v, rz]` (local z bending, `Iz`) or `[w,
    /// ry]` (local y bending, `Iy`) — the `Iy` block's off-diagonal
    /// (shear/moment coupling) terms carry the opposite sign from `Iz`'s,
    /// the standard result of `y`/`z` forming a right-handed triad with
    /// `x`: positive rotation about `+y` produces a *negative* `w` slope,
    /// where positive rotation about `+z` produces a *positive* `v` slope.
    fn local_elastic_stiffness(&self, length: f64) -> SpatialElementMatrix {
        let (e, g, a, j, iy, iz) = (self.e, self.g, self.a, self.j, self.iy, self.iz);
        let l = length;
        let mut k = SpatialElementMatrix::zeros();

        let ea_l = e * a / l;
        k[(0, 0)] = ea_l;
        k[(6, 6)] = ea_l;
        k[(0, 6)] = -ea_l;
        k[(6, 0)] = -ea_l;

        let gj_l = g * j / l;
        k[(3, 3)] = gj_l;
        k[(9, 9)] = gj_l;
        k[(3, 9)] = -gj_l;
        k[(9, 3)] = -gj_l;

        // Bending about local z: [v1, rz1, v2, rz2] = indices [1, 5, 7, 11].
        let eiz = e * iz;
        let z_dof = [1, 5, 7, 11];
        #[rustfmt::skip]
        let z_block = [
            [ 12.0*eiz/l.powi(3),   6.0*eiz/l.powi(2), -12.0*eiz/l.powi(3),   6.0*eiz/l.powi(2)],
            [  6.0*eiz/l.powi(2),       4.0*eiz/l,       -6.0*eiz/l.powi(2),      2.0*eiz/l],
            [-12.0*eiz/l.powi(3),  -6.0*eiz/l.powi(2),  12.0*eiz/l.powi(3),  -6.0*eiz/l.powi(2)],
            [  6.0*eiz/l.powi(2),       2.0*eiz/l,       -6.0*eiz/l.powi(2),      4.0*eiz/l],
        ];
        for (bi, &gi) in z_dof.iter().enumerate() {
            for (bj, &gj) in z_dof.iter().enumerate() {
                k[(gi, gj)] = z_block[bi][bj];
            }
        }

        // Bending about local y: [w1, ry1, w2, ry2] = indices [2, 4, 8, 10];
        // off-diagonal signs flipped relative to the z block (see doc comment).
        let eiy = e * iy;
        let y_dof = [2, 4, 8, 10];
        #[rustfmt::skip]
        let y_block = [
            [ 12.0*eiy/l.powi(3),  -6.0*eiy/l.powi(2), -12.0*eiy/l.powi(3),  -6.0*eiy/l.powi(2)],
            [ -6.0*eiy/l.powi(2),       4.0*eiy/l,        6.0*eiy/l.powi(2),      2.0*eiy/l],
            [-12.0*eiy/l.powi(3),   6.0*eiy/l.powi(2),  12.0*eiy/l.powi(3),   6.0*eiy/l.powi(2)],
            [ -6.0*eiy/l.powi(2),       2.0*eiy/l,        6.0*eiy/l.powi(2),      4.0*eiy/l],
        ];
        for (bi, &gi) in y_dof.iter().enumerate() {
            for (bj, &gj) in y_dof.iter().enumerate() {
                k[(gi, gj)] = y_block[bi][bj];
            }
        }

        if self.shear.is_some() {
            let (phi_y, phi_z) = self.phis(l);
            put_block(
                &mut k,
                [1, 5, 7, 11],
                timoshenko_block(eiz, l, phi_z),
                1.0,
                false,
            );
            put_block(
                &mut k,
                [2, 4, 8, 10],
                timoshenko_block(eiy, l, phi_y),
                1.0,
                true,
            );
        }
        k
    }

    /// Local resisting force and tangent, spatial counterpart of the planar `local_response`: for
    /// `PDelta3` the force is `(K + Kg(N)) d` and the tangent `K + Kg(N)` with `N` the elastic axial force.
    fn local_response(
        &self,
        k_local: &SpatialElementMatrix,
        d_local: &SpatialElementVector,
        length: f64,
    ) -> (SpatialElementVector, SpatialElementMatrix) {
        if self.release_z != 0 || self.release_y != 0 {
            let mut k = *k_local;
            if self.p_delta() {
                k += self.geometric_stiffness((k_local * d_local)[6], length);
            }
            let k = condense(&k, None, &self.released());
            return (k * d_local, k);
        }
        let mut resistance = k_local * d_local;
        if !self.p_delta() {
            return (resistance, *k_local);
        }
        let kg = self.geometric_stiffness(resistance[6], length); // tension-positive axial force at node j
        resistance += kg * d_local;
        (resistance, k_local + kg)
    }

    /// First-order (linearized) geometric-stiffness correction from the
    /// current axial force `p` (tension positive), added to the elastic
    /// bending blocks for `GeomTransf3::PDelta3` — the spatial analogue of
    /// planar `ElasticBeamColumn::geometric_stiffness` (see its doc comment
    /// for the "linearized, not full corotational" caveat, which applies
    /// identically here). Corrects *both* bending planes: the standard
    /// consistent geometric-stiffness block depends only on the transverse
    /// shape functions and axial force, not on `EI`, so it's the exact same
    /// numeric block in each plane — but expressed in `[w, ry]` rather than
    /// `[v, rz]`, its off-diagonal (shear/rotation coupling) entries flip
    /// sign for the same reason `local_elastic_stiffness`'s `y_block` does
    /// relative to `z_block` (see that method's doc comment): `ry = -dw/dx`
    /// while `rz = +dv/dx`, and this block's off-diagonal terms are each
    /// linear in exactly one rotation, so substituting the sign-flipped
    /// rotation flips exactly those terms, leaving the pure-translation and
    /// pure-rotation entries unchanged.
    fn geometric_stiffness(&self, p: f64, length: f64) -> SpatialElementMatrix {
        let l = length;
        let mut kg = SpatialElementMatrix::zeros();
        if self.shear.is_some() {
            let (phi_y, phi_z) = self.phis(l);
            put_block(
                &mut kg,
                [1, 5, 7, 11],
                timoshenko_geometric_block(l, phi_z),
                p,
                false,
            );
            put_block(
                &mut kg,
                [2, 4, 8, 10],
                timoshenko_geometric_block(l, phi_y),
                p,
                true,
            );
            return kg;
        }

        // Bending about local z: [v1, rz1, v2, rz2] = indices [1, 5, 7, 11].
        let z_dof = [1, 5, 7, 11];
        #[rustfmt::skip]
        let z_block = [
            [ 6.0/5.0,       l/10.0,      -6.0/5.0,       l/10.0],
            [   l/10.0,  2.0*l*l/15.0,      -l/10.0,   -l*l/30.0],
            [-6.0/5.0,      -l/10.0,       6.0/5.0,      -l/10.0],
            [   l/10.0,    -l*l/30.0,      -l/10.0,  2.0*l*l/15.0],
        ];
        for (bi, &gi) in z_dof.iter().enumerate() {
            for (bj, &gj) in z_dof.iter().enumerate() {
                kg[(gi, gj)] = (p / l) * z_block[bi][bj];
            }
        }

        // Bending about local y: [w1, ry1, w2, ry2] = indices [2, 4, 8, 10];
        // off-diagonal (w-ry coupling) signs flipped relative to the z
        // block — see this method's doc comment.
        let y_dof = [2, 4, 8, 10];
        #[rustfmt::skip]
        let y_block = [
            [ 6.0/5.0,      -l/10.0,      -6.0/5.0,      -l/10.0],
            [  -l/10.0,  2.0*l*l/15.0,       l/10.0,   -l*l/30.0],
            [-6.0/5.0,       l/10.0,       6.0/5.0,       l/10.0],
            [  -l/10.0,    -l*l/30.0,       l/10.0,  2.0*l*l/15.0],
        ];
        for (bi, &gi) in y_dof.iter().enumerate() {
            for (bj, &gj) in y_dof.iter().enumerate() {
                kg[(gi, gj)] = (p / l) * y_block[bi][bj];
            }
        }

        kg
    }

    pub(super) fn form_tangent_and_resistance(
        &self,
        node_i: &Node3,
        node_j: &Node3,
    ) -> (SpatialElementMatrix, SpatialElementVector) {
        let (length, r) = self.transform.local_axes(node_i, node_j);
        let t = GeomTransf3::rotation_matrix(&r);
        let k_local = self.local_elastic_stiffness(length);

        let d_global = SpatialElementVector::from_iterator(
            node_i
                .displacement
                .iter()
                .chain(node_j.displacement.iter())
                .copied(),
        );
        let d_local = t * d_global;

        let (resistance_local, k_total_local) = self.local_response(&k_local, &d_local, length);
        let resistance = t.transpose() * resistance_local;
        let k = t.transpose() * k_total_local * t;

        (k, resistance)
    }

    /// Local nodal force, spatial counterpart of the planar `local_force`
    /// above — same `resistance_local` value `form_tangent_and_resistance`
    /// already computes and discards, recomputed fresh (cheap, stateless).
    pub(super) fn local_force(&self, node_i: &Node3, node_j: &Node3) -> SpatialElementVector {
        let (length, r) = self.transform.local_axes(node_i, node_j);
        let t = GeomTransf3::rotation_matrix(&r);
        let k_local = self.local_elastic_stiffness(length);
        let d_global = SpatialElementVector::from_iterator(
            node_i
                .displacement
                .iter()
                .chain(node_j.displacement.iter())
                .copied(),
        );
        self.local_response(&k_local, &(t * d_global), length).0
    }

    /// Equivalent nodal load (global coordinates) from a uniform local-axis
    /// load: axial `wx` plus transverse `wy`/`wz` (force/length, local
    /// `+y`/`+z` directions). The transverse part is the
    /// direct spatial generalization of planar `ElasticBeamColumn::
    /// form_load_vector`'s consistent (virtual-work) Hermite-cubic
    /// equivalent load, applied independently in each bending plane. The
    /// `wy`-induced terms (`[v, rz]`, indices `[1,5,7,11]`) are numerically
    /// identical to the planar formula; the `wz`-induced terms (`[w, ry]`,
    /// indices `[2,4,8,10]`) carry the same rotation-coefficient sign flip
    /// as `local_elastic_stiffness`'s `y_block` relative to `z_block` (`ry
    /// = -dw/dx` vs `rz = +dv/dx`) — verified against Xara/OpenSees's
    /// `ElasticBeam3d::addLoad`'s `Beam3dUniformLoad` fixed-end-force
    /// derivation (`q0`: `MI=-Mz, MJ=Mz` for the `wy`-driven `z`-bending
    /// pair and `MI=My, MJ=-My` for the `wz`-driven `y`-bending pair, each
    /// negated here since a fixed-end restraint force is the negative of
    /// the equivalent nodal load it corresponds to), not just asserted by
    /// analogy to the planar case.
    pub(super) fn form_load_vector(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        wx: f64,
        wy: f64,
        wz: f64,
    ) -> SpatialElementVector {
        if wx == 0.0 && wy == 0.0 && wz == 0.0 {
            return SpatialElementVector::zeros();
        }
        let (length, r) = self.transform.local_axes(node_i, node_j);
        let t = GeomTransf3::rotation_matrix(&r);
        t.transpose() * self.condensed_load(length, self.uniform_load_local(length, wx, wy, wz))
    }

    /// `form_load_vector`'s equivalent nodal load in the element-local
    /// frame `local_force` reports in.
    pub(super) fn form_local_load_vector(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        wx: f64,
        wy: f64,
        wz: f64,
    ) -> SpatialElementVector {
        let (length, _r) = self.transform.local_axes(node_i, node_j);
        self.condensed_load(length, self.uniform_load_local(length, wx, wy, wz))
    }

    /// With shear deformation, the fixed-end forces of the shear-flexible member in each plane (`shear_flexible_load`;
    /// a uniform load's are unchanged, kept for any load whose end moments differ).
    fn uniform_load_local(&self, l: f64, wx: f64, wy: f64, wz: f64) -> SpatialElementVector {
        let mut f = super::uniform_load::spatial_local(l, wx, wy, wz);
        let (phi_y, phi_z) = self.phis(l);
        shear_flexible_load(&mut f, [1, 5, 7, 11], l, phi_z, false);
        shear_flexible_load(&mut f, [2, 4, 8, 10], l, phi_y, true);
        f
    }

    /// Lumped mass: half the element's total mass at each node's three
    /// translational DOFs, zero rotational contribution — same
    /// simplification as planar `ElasticBeamColumn::form_mass`.
    pub(super) fn form_mass(&self, node_i: &Node3, node_j: &Node3) -> SpatialElementVector {
        let (length, _r) = self.transform.local_axes(node_i, node_j);
        let half = self.density * self.a * length / 2.0;
        let mut mass = SpatialElementVector::zeros();
        for dof in [0, 1, 2, 6, 7, 8] {
            mass[dof] = half;
        }
        mass
    }
}

#[cfg(test)]
mod spatial_tests {
    use nalgebra::Matrix3;

    use super::*;

    /// A cantilever along global x with `vec_xz = [0, 0, 1]` (global z),
    /// which makes local `[x, y, z] = global [x, y, z]` exactly (`R` is the
    /// identity) — isolates the local stiffness formula itself from the
    /// `GeomTransf3` rotation, which `transform.rs`'s and `truss.rs`'s own
    /// tests already cover for the transform-only case. With `node_i` fully
    /// fixed, the free-DOF system reduces to `local_elastic_stiffness`'s
    /// `[6..12, 6..12]` block applied directly (no rotation needed), so tip
    /// displacements can be checked against textbook cantilever closed
    /// forms for axial, biaxial bending, and torsion simultaneously (all
    /// four modes are decoupled in a prismatic doubly-symmetric section).
    #[test]
    fn axis_aligned_cantilever_matches_closed_form_axial_biaxial_bending_and_torsion() {
        let (e, g, a, j, iy, iz) = (30_000.0, 12_000.0, 20.0, 5.0, 400.0, 800.0);
        let length = 100.0;
        let transform = GeomTransf3::linear([0.0, 0.0, 1.0]);
        let beam = ElasticBeamColumn3::new(
            Node3Id::default(),
            Node3Id::default(),
            e,
            g,
            a,
            j,
            iy,
            iz,
            transform,
        );

        let node_i = Node3::new([0.0, 0.0, 0.0]);
        let node_j = Node3::new([length, 0.0, 0.0]);
        let (geom_length, r) = beam.transform.local_axes(&node_i, &node_j);
        assert_eq!(geom_length, length);
        assert!(
            (r - Matrix3::identity()).norm() < 1e-12,
            "vec_xz=[0,0,1] with a member along x must give R = identity"
        );

        let k_local = beam.local_elastic_stiffness(length);

        // node_i fixed at zero, so the free (node_j) system is exactly
        // k_local's bottom-right 6x6 block.
        let k_free = k_local.fixed_view::<6, 6>(6, 6).into_owned();
        let (axial_force, fy, fz, torque) = (100.0, 50.0, 30.0, 20.0);
        // [ux, uy, uz, rx, ry, rz] at node_j; no applied end moments (my, mz).
        let f = SVector::<f64, 6>::from_row_slice(&[axial_force, fy, fz, torque, 0.0, 0.0]);
        let d = k_free
            .lu()
            .solve(&f)
            .expect("k_free is nonsingular for a real prismatic section");

        let expected_ux = axial_force * length / (e * a);
        let expected_uy = fy * length.powi(3) / (3.0 * e * iz);
        let expected_rz = fy * length.powi(2) / (2.0 * e * iz);
        let expected_uz = fz * length.powi(3) / (3.0 * e * iy);
        let expected_ry = -fz * length.powi(2) / (2.0 * e * iy);
        let expected_rx = torque * length / (g * j);

        let tol = 1e-9;
        assert!(
            (d[0] - expected_ux).abs() < tol,
            "axial: {} vs {}",
            d[0],
            expected_ux
        );
        assert!(
            (d[1] - expected_uy).abs() < tol,
            "z-bending deflection: {} vs {}",
            d[1],
            expected_uy
        );
        assert!(
            (d[5] - expected_rz).abs() < tol,
            "z-bending rotation: {} vs {}",
            d[5],
            expected_rz
        );
        assert!(
            (d[2] - expected_uz).abs() < tol,
            "y-bending deflection: {} vs {}",
            d[2],
            expected_uz
        );
        assert!(
            (d[4] - expected_ry).abs() < tol,
            "y-bending rotation: {} vs {}",
            d[4],
            expected_ry
        );
        assert!(
            (d[3] - expected_rx).abs() < tol,
            "torsion: {} vs {}",
            d[3],
            expected_rx
        );
    }

    /// The same cantilever driven through the full `form_tangent_and_
    /// resistance` (transform included, not just the local block) with a
    /// skew member and a non-trivial orientation, checked by round-tripping:
    /// applying the closed-form local displacement (rotated into global
    /// coordinates) must reproduce the applied global load exactly, proving
    /// `GeomTransf3`/the local stiffness compose correctly rather than
    /// being separately-plausible but inconsistent.
    #[test]
    fn skew_cantilever_transform_round_trips_a_known_local_solution() {
        let (e, g, a, j, iy, iz) = (30_000.0, 12_000.0, 20.0, 5.0, 400.0, 800.0);
        let node_i = Node3::new([0.0, 0.0, 0.0]);
        let node_j = Node3::new([3.0, 4.0, 12.0]); // length 13, skew in all three axes
        let transform = GeomTransf3::linear([1.0, 0.0, 0.0]);
        let beam = ElasticBeamColumn3::new(
            Node3Id::default(),
            Node3Id::default(),
            e,
            g,
            a,
            j,
            iy,
            iz,
            transform,
        );

        let (length, r) = beam.transform.local_axes(&node_i, &node_j);
        assert!((length - 13.0).abs() < 1e-12);

        // A purely local axial elongation at node_j: local d = [delta,0,0,0,0,0].
        let delta = 0.005;
        let mut local_d = SVector::<f64, 6>::zeros();
        local_d[0] = delta;
        let global_d_j = r.transpose() * local_d.fixed_rows::<3>(0).into_owned();
        let global_rot_j = r.transpose() * local_d.fixed_rows::<3>(3).into_owned();

        let mut node_j_displaced = node_j.clone();
        node_j_displaced.displacement[0] = global_d_j[0];
        node_j_displaced.displacement[1] = global_d_j[1];
        node_j_displaced.displacement[2] = global_d_j[2];
        node_j_displaced.displacement[3] = global_rot_j[0];
        node_j_displaced.displacement[4] = global_rot_j[1];
        node_j_displaced.displacement[5] = global_rot_j[2];

        let (_, resistance) = beam.form_tangent_and_resistance(&node_i, &node_j_displaced);

        // Pure axial elongation should produce a pure axial force pair,
        // recoverable via the same projection `Truss3`'s skew test uses.
        let expected_axial_force = e * a * delta / length;
        let axial_disp_of_force = resistance
            .fixed_rows::<3>(6)
            .into_owned()
            .dot(&r.row(0).transpose());
        assert!((axial_disp_of_force - expected_axial_force).abs() < 1e-9);
    }
}

#[cfg(test)]
mod timoshenko_tests {
    use super::*;

    fn shear(avy: f64, avz: f64, geom_nonlinear: bool) -> Option<ShearDeformation> {
        Some(ShearDeformation {
            g: 12_000.0,
            avy,
            avz,
            geom_nonlinear,
        })
    }

    /// A cantilever's tip under end shear: `P L^3 / 3EI + P L / (G Av)`, the tip rotation `P L^2 / 2EI` unchanged
    /// (exact for a Timoshenko beam), in both planes of the 3D beam and in 2D.
    /// A triangle load on a shear-flexible member (φ = 1.5): the end forces of a fixed-fixed member against a mesh
    /// of 400 uniformly loaded pieces, whose fixed-end forces are exact (no correction for a uniform load); and the
    /// closed form 3.2, 1.5333, 6.8, -1.8 for L = 2 and the load rising to 10.
    #[test]
    fn trapezoid_load_gets_shear_flexible_fixed_end_forces() {
        let beam = |g: f64| {
            ElasticBeamColumn::new(
                NodeId::default(),
                NodeId::default(),
                1.0,
                1.0,
                1.0,
                GeomTransf::Linear,
            )
            .with_shear(Some(ShearDeformation {
                g,
                avy: 2.0,
                avz: 0.0,
                geom_nonlinear: false,
            }))
        };
        let (l, w) = (2.0, 10.0);
        let member = beam(1.0); // φ = 12 / (4 · 1 · 2) = 1.5
        let f = member.beam_load_local(l, &ElementLoad::trapezoid(0.0, 0.0, 0.0, w));
        for (got, want) in [
            (f[1], 3.2),
            (f[2], 1.6 - 0.2 / 3.0),
            (f[4], 6.8),
            (f[5], -1.8),
        ] {
            assert!((got - want).abs() < 1e-12, "{got} vs {want}");
        }
        let uniform = member.beam_load_local(l, &ElementLoad::uniform(0.0, w));
        assert!(
            (uniform[2] - w * l * l / 12.0).abs() < 1e-12
                && (uniform[1] - w * l / 2.0).abs() < 1e-12
        );

        let n = 400;
        let h = l / n as f64;
        let dofs = 2 * (n + 1);
        let mut k = nalgebra::DMatrix::<f64>::zeros(dofs, dofs);
        let mut p = nalgebra::DVector::<f64>::zeros(dofs);
        let ke = member.local_elastic_stiffness(h);
        for e in 0..n {
            let q = w * (e as f64 + 0.5) * h / l;
            let fe = member.beam_load_local(h, &ElementLoad::uniform(0.0, q));
            let map = [(1, 2 * e), (2, 2 * e + 1), (4, 2 * e + 2), (5, 2 * e + 3)];
            for &(a, ga) in &map {
                p[ga] += fe[a];
                for &(b, gb) in &map {
                    k[(ga, gb)] += ke[(a, b)];
                }
            }
        }
        let free: Vec<usize> = (2..dofs - 2).collect();
        let kff = nalgebra::DMatrix::from_fn(free.len(), free.len(), |a, b| k[(free[a], free[b])]);
        let pf = nalgebra::DVector::from_fn(free.len(), |a, _| p[free[a]]);
        let u = kff.lu().solve(&pf).unwrap();
        // The member's equivalent nodal load at its ends: what the pieces' loads put there, less what the free
        // nodes' displacements take back.
        let end = |g: usize| {
            p[g] - free
                .iter()
                .enumerate()
                .map(|(a, &gf)| k[(g, gf)] * u[a])
                .sum::<f64>()
        };
        for (got, want) in [
            (end(0), f[1]),
            (end(1), f[2]),
            (end(dofs - 2), f[4]),
            (end(dofs - 1), f[5]),
        ] {
            assert!((got - want).abs() < 1e-4, "mesh {got} vs {want}");
        }
    }

    #[test]
    fn cantilever_tip_adds_the_shear_deflection() {
        let (e, g, a, j, iy, iz, l) = (30_000.0, 12_000.0, 20.0, 5.0, 400.0, 800.0, 40.0);
        let (avy, avz) = (15.0, 10.0);
        let beam = ElasticBeamColumn3::new(
            Node3Id::default(),
            Node3Id::default(),
            e,
            g,
            a,
            j,
            iy,
            iz,
            GeomTransf3::linear([0.0, 0.0, 1.0]),
        )
        .with_shear(shear(avy, avz, false));
        let k = beam
            .local_elastic_stiffness(l)
            .fixed_view::<6, 6>(6, 6)
            .into_owned();
        let (fy, fz) = (50.0, 30.0);
        let d = k
            .lu()
            .solve(&SVector::<f64, 6>::from_row_slice(&[
                0.0, fy, fz, 0.0, 0.0, 0.0,
            ]))
            .unwrap();
        let close = |x: f64, y: f64| (x - y).abs() < 1e-9 * y.abs().max(1.0);
        assert!(
            close(d[1], fy * l.powi(3) / (3.0 * e * iz) + fy * l / (g * avy)),
            "uy {}",
            d[1]
        );
        assert!(close(d[5], fy * l * l / (2.0 * e * iz)), "rz {}", d[5]);
        assert!(
            close(d[2], fz * l.powi(3) / (3.0 * e * iy) + fz * l / (g * avz)),
            "uz {}",
            d[2]
        );
        assert!(close(d[4], -fz * l * l / (2.0 * e * iy)), "ry {}", d[4]);

        let planar = ElasticBeamColumn::new(
            NodeId::default(),
            NodeId::default(),
            e,
            a,
            iz,
            GeomTransf::Linear,
        )
        .with_shear(Some(ShearDeformation {
            g,
            avy,
            avz: 0.0,
            geom_nonlinear: false,
        }));
        let k = planar
            .local_elastic_stiffness(l)
            .fixed_view::<3, 3>(3, 3)
            .into_owned();
        let d = k.lu().solve(&SVector::<f64, 3>::new(0.0, fy, 0.0)).unwrap();
        assert!(close(
            d[1],
            fy * l.powi(3) / (3.0 * e * iz) + fy * l / (g * avy)
        ));
        assert!(close(d[2], fy * l * l / (2.0 * e * iz)));
    }

    /// A very large shear area recovers the Euler-Bernoulli stiffness and geometric stiffness, and the geometric
    /// stiffness applies only with `geom_nonlinear`, whatever the transformation.
    #[test]
    fn stiff_shear_recovers_euler_bernoulli_and_p_delta_follows_the_flag() {
        let (e, a, iz, l) = (30_000.0, 20.0, 800.0, 40.0);
        let eb = ElasticBeamColumn::new(
            NodeId::default(),
            NodeId::default(),
            e,
            a,
            iz,
            GeomTransf::PDelta,
        );
        let tim = eb.clone().with_shear(Some(ShearDeformation {
            g: 1e30,
            avy: 1.0,
            avz: 0.0,
            geom_nonlinear: true,
        }));
        let rel = |x: SMatrix<f64, 6, 6>, y: SMatrix<f64, 6, 6>| (x - y).norm() / y.norm();
        assert!(
            rel(
                tim.local_elastic_stiffness(l),
                eb.local_elastic_stiffness(l)
            ) < 1e-12
        );
        assert!(
            rel(
                tim.geometric_stiffness(-3.0, l),
                eb.geometric_stiffness(-3.0, l)
            ) < 1e-12
        );
        assert!(tim.p_delta() && eb.p_delta());
        let linear = eb.clone().with_shear(Some(ShearDeformation {
            g: 1e30,
            avy: 1.0,
            avz: 0.0,
            geom_nonlinear: false,
        }));
        assert!(
            !linear.p_delta(),
            "OpenSees' Timoshenko beam ignores the PDelta transformation"
        );
        let corot = ElasticBeamColumn::new(
            NodeId::default(),
            NodeId::default(),
            e,
            a,
            iz,
            GeomTransf::Corotational,
        )
        .with_shear(Some(ShearDeformation {
            g: 1.0,
            avy: 1.0,
            avz: 0.0,
            geom_nonlinear: false,
        }));
        assert!(!corot.corotational());
    }
}
