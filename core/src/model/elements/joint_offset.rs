//! Rigid end offsets of a frame member (OpenSees `geomTransf ... -jntOffset dI dJ`): the deformable part of the member
//! runs between the offset points `x_i + d_i` and `x_j + d_j`, joined to its nodes by rigid arms. An offset point moves
//! with its node as a rigid body under small rotations, `u' = u + theta x d`, so the element is formed on two virtual
//! nodes at the offset points and its stiffness and nodal forces are carried back to the real nodes by that map
//! (`K = A^T K' A`, `f = A^T f'`). Local forces, fiber responses and the lumped mass are those of the deformable part, as
//! in OpenSees, where `LinearCrdTransf` reports basic forces over the deformable length and beam masses lump on it
//! without the arms. Only small-displacement geometry is offset; a corotational member with offsets is refused at input.

use nalgebra::{SMatrix, SVector};

use super::super::{Node, Node3};

/// Global offset vectors from node i and node j to the ends of the deformable part.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JointOffsets<const NDIM: usize> {
    pub i: [f64; NDIM],
    pub j: [f64; NDIM],
}

impl<const NDIM: usize> JointOffsets<NDIM> {
    /// `None` for two zero vectors, so members without offsets keep the direct path.
    pub fn new(i: [f64; NDIM], j: [f64; NDIM]) -> Option<Self> {
        (i.iter().chain(j.iter()).any(|v| *v != 0.0)).then_some(JointOffsets { i, j })
    }
}

impl JointOffsets<2> {
    /// The virtual node at end `end` (0 = i, 1 = j): coordinates shifted by the offset, state carried by the rigid arm.
    pub(crate) fn node(&self, node: &Node, end: usize) -> Node {
        let d = if end == 0 { self.i } else { self.j };
        let arm = |u: [f64; 3]| [u[0] - u[2] * d[1], u[1] + u[2] * d[0], u[2]];
        Node {
            coords: [node.coords[0] + d[0], node.coords[1] + d[1]],
            displacement: arm(node.displacement),
            velocity: arm(node.velocity),
            acceleration: arm(node.acceleration),
            ..node.clone()
        }
    }

    /// `d' = A d` over `[ux, uy, rz]` at each end.
    pub(crate) fn matrix(&self) -> SMatrix<f64, 6, 6> {
        let mut a = SMatrix::<f64, 6, 6>::identity();
        for (k, d) in [self.i, self.j].iter().enumerate() {
            a[(3 * k, 3 * k + 2)] = -d[1];
            a[(3 * k + 1, 3 * k + 2)] = d[0];
        }
        a
    }

    pub(crate) fn tangent(
        &self,
        (k, f): (SMatrix<f64, 6, 6>, SVector<f64, 6>),
    ) -> (SMatrix<f64, 6, 6>, SVector<f64, 6>) {
        let a = self.matrix();
        (a.transpose() * k * a, a.transpose() * f)
    }

    pub(crate) fn force(&self, f: SVector<f64, 6>) -> SVector<f64, 6> {
        self.matrix().transpose() * f
    }
}

impl JointOffsets<3> {
    /// The virtual node at end `end` (0 = i, 1 = j), as in 2D: `u' = u + theta x d`.
    pub(crate) fn node(&self, node: &Node3, end: usize) -> Node3 {
        let d = if end == 0 { self.i } else { self.j };
        let arm = |u: [f64; 6]| {
            let t = [u[3], u[4], u[5]];
            [
                u[0] + t[1] * d[2] - t[2] * d[1],
                u[1] + t[2] * d[0] - t[0] * d[2],
                u[2] + t[0] * d[1] - t[1] * d[0],
                u[3],
                u[4],
                u[5],
            ]
        };
        Node3 {
            coords: [
                node.coords[0] + d[0],
                node.coords[1] + d[1],
                node.coords[2] + d[2],
            ],
            displacement: arm(node.displacement),
            velocity: arm(node.velocity),
            acceleration: arm(node.acceleration),
            ..node.clone()
        }
    }

    /// `d' = A d` over `[ux, uy, uz, rx, ry, rz]` at each end: `theta x d = -[d]x theta`.
    pub(crate) fn matrix(&self) -> SMatrix<f64, 12, 12> {
        let mut a = SMatrix::<f64, 12, 12>::identity();
        for (k, d) in [self.i, self.j].iter().enumerate() {
            let (r, c) = (6 * k, 6 * k + 3);
            a[(r, c + 1)] = d[2];
            a[(r, c + 2)] = -d[1];
            a[(r + 1, c)] = -d[2];
            a[(r + 1, c + 2)] = d[0];
            a[(r + 2, c)] = d[1];
            a[(r + 2, c + 1)] = -d[0];
        }
        a
    }

    pub(crate) fn tangent(
        &self,
        (k, f): (SMatrix<f64, 12, 12>, SVector<f64, 12>),
    ) -> (SMatrix<f64, 12, 12>, SVector<f64, 12>) {
        let a = self.matrix();
        (a.transpose() * k * a, a.transpose() * f)
    }

    pub(crate) fn force(&self, f: SVector<f64, 12>) -> SVector<f64, 12> {
        self.matrix().transpose() * f
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 3D arm matrix is the cross product it stands for: `A` applied to a node's state gives the virtual node's.
    #[test]
    fn matrix_matches_the_rigid_arm() {
        let o = JointOffsets::new([0.3, -0.2, 0.5], [-0.4, 0.1, 0.0]).unwrap();
        let mut n = Node3::new([1.0, 2.0, 3.0]);
        n.displacement = [0.01, -0.02, 0.03, 0.004, -0.005, 0.006];
        let mut d = SVector::<f64, 12>::zeros();
        d.fixed_rows_mut::<6>(0).copy_from_slice(&n.displacement);
        let v = o.node(&n, 0);
        let mapped = o.matrix() * d;
        for k in 0..6 {
            assert!((mapped[k] - v.displacement[k]).abs() < 1e-15);
        }
    }

    #[test]
    fn zero_offsets_are_none() {
        assert!(JointOffsets::new([0.0; 2], [0.0; 2]).is_none());
    }
}
