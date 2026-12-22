use std::hash::{DefaultHasher, Hash, Hasher};

use crate::model::NodeKey;
use nalgebra::{DMatrix, DVector, SymmetricEigen};

use crate::model::{Domain, ElementOps};

use super::{AnalysisError, SparseSolver};

/// One computed mode: natural circular frequency (rad/time) and the
/// corresponding free-DOF mode shape, M-normalized (`shape^T * M * shape = 1`)
/// — the normalization modal damping needs to apply a per-mode
/// damping ratio consistently.
#[derive(Debug, Clone)]
pub struct Mode {
    pub frequency: f64,
    pub shape: DVector<f64>,
}

/// Identifies an eigenproblem: a 128-bit hash of the free-DOF stiffness (pattern and value bits) and lumped mass at the
/// domain's committed state. Equal keys mean `modal_analysis` would return the same modes, so a caller running several
/// analyses on one unchanged model (a response spectrum case per direction) solves it once.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ModalKey([u64; 2]);

/// The [`ModalKey`] of `domain` as it stands. Assembles `K`, but does not factor it.
pub fn modal_key<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &mut Domain<NDIM, NDOF, NId, E>,
) -> Result<ModalKey, AnalysisError>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    domain.validate().map_err(AnalysisError::InvalidModel)?;
    let mass = domain.assemble_mass_diagonal();
    let (k, _resistance) = domain.assemble_tangent_and_resistance(domain.committed_time())?;
    Ok(ModalKey([0_u64, 1].map(|seed| {
        let mut h = DefaultHasher::new();
        seed.hash(&mut h);
        k.symbolic().col_ptr().hash(&mut h);
        k.symbolic().row_idx().hash(&mut h);
        for v in k.val().iter().chain(mass.iter()) {
            h.write_u64(v.to_bits());
        }
        h.finish()
    })))
}

/// A shift-invert Lanczos eigensolver (shift = 0, so the operator is simply
/// `K^-1 * M`), not a dense full-spectrum `nalgebra::SymmetricEigen` and
/// not an ARPACK FFI binding either. Two things made the earlier dense
/// choice wrong beyond just performance, once `SparseSolver` itself went
/// sparse:
///
/// - **Memory.** A dense N×N matrix costs O(n²) regardless of how sparse
///   the model actually is — on a model `SparseSolver` handles comfortably,
///   the dense eigensolve path could exhaust a wasm worker's memory before
///   it's even "slow". `Domain` no longer builds one for this at all.
/// - **Shape of the problem.** A full-spectrum solve computes *all* n
///   eigenpairs even when only the lowest `num_modes` are wanted — the
///   usual case, and the one modal-superposition damping actually
///   needs. Lanczos naturally converges the extreme eigenvalues of the
///   shift-inverted operator first, so asking for just `num_modes` does
///   the proportionate amount of work.
///
/// This isn't "roll our own ARPACK": the hard numerical pieces are both
/// already library code — `SparseSolver`'s sparse LU, factored once and
/// reused for each shift-invert solve `K*w = M*v`, and
/// `nalgebra::SymmetricEigen` for the small
/// `m*m` (`m` = Lanczos subspace size, not `n`) projected tridiagonal
/// eigenproblem. What's ours is the well-understood outer Lanczos
/// recurrence and (full, since `m` is always small) M-orthogonal
/// re-orthogonalization loop.
///
/// Only `shift = 0` is supported (find the `num_modes` lowest natural
/// frequencies) — by far the standard structural-dynamics case. A nonzero
/// shift (targeting modes near a chosen frequency, or handling a
/// near-singular `K` for buckling analysis) is a natural extension, not
/// implemented until something actually needs it.
///
/// `M` (lumped, `Node::mass`) must be diagonal and non-negative, with at
/// least `num_modes` strictly positive entries; massless DOFs are
/// statically condensed. The result always holds exactly `num_modes` modes,
/// or is an error.
///
/// The recurrence starts from a pseudo-random vector and, when it breaks
/// down (its Krylov space is invariant before the subspace is full, which
/// happens with repeated eigenvalues and with few massive DOFs, e.g. rigid
/// diaphragms), continues from a fresh vector M-orthogonal to the basis, so
/// every mode in the range of `K^-1 * M` is reachable.
///
/// Generic over the same kinematic profile as `Domain`/`Analysis` (see
/// `Domain`'s doc comment) — the Lanczos recurrence and mass-normalization
/// above only ever touch `domain` through its generic free-DOF assembly
/// interface (`assemble_mass_diagonal`, `num_free_dofs`,
/// `assemble_tangent_and_resistance`), never anything DOF-count-specific,
/// so one implementation covers both `Domain`/`Domain3` — inferred from
/// `domain`'s concrete type at each call site, same as
/// `AnalysisBuilder::build`.
pub fn modal_analysis<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &mut Domain<NDIM, NDOF, NId, E>,
    num_modes: usize,
) -> Result<Vec<Mode>, AnalysisError>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    domain.validate().map_err(AnalysisError::InvalidModel)?;
    let mass = domain.assemble_mass_diagonal();
    let n = domain.num_free_dofs();

    if num_modes == 0 || num_modes > n {
        return Err(AnalysisError::InvalidModeCount {
            requested: num_modes,
            free_dofs: n,
        });
    }
    // Massless DOFs (typically rotations with no rotational inertia) are
    // allowed: `K^-1 * M` is then rank-deficient, which only removes the
    // infinite-frequency modes, and the recovered shapes statically condense
    // those DOFs. Negative mass cannot produce real modes; fewer massive DOFs
    // than requested modes cannot produce the modes asked for (`K^-1 * M` has
    // only that many finite-frequency eigenpairs), reported as
    // `InvalidModeCount` with `free_dofs` = the number of DOFs that carry mass.
    if mass.iter().any(|&m| m < 0.0) {
        return Err(AnalysisError::SingularSystem);
    }
    let massive = mass.iter().filter(|&&m| m > 0.0).count();
    if massive < num_modes {
        return Err(AnalysisError::InvalidModeCount {
            requested: num_modes,
            free_dofs: massive,
        });
    }

    let (k, _resistance) = domain.assemble_tangent_and_resistance(domain.committed_time())?;
    let solver = SparseSolver::new();
    // K is unchanged throughout Lanczos; only the right-hand side varies.
    let factorization = solver.factor(&k)?;

    let m_dot =
        |x: &DVector<f64>, y: &DVector<f64>| -> f64 { (0..n).map(|i| x[i] * mass[i] * y[i]).sum() };
    let m_norm = |x: &DVector<f64>| -> f64 { m_dot(x, x).sqrt() };
    let operator = |x: &DVector<f64>| factorization.solve(&mass.component_mul(x));
    // Full M-orthogonal re-orthogonalization against every basis vector, done
    // twice ("twice is enough") — cheap since the subspace is always small,
    // and necessary since the three-term recurrence alone loses orthogonality
    // to rounding error within a handful of steps.
    let orthogonalize = |w: &mut DVector<f64>, basis: &[DVector<f64>]| {
        for _ in 0..2 {
            for v in basis {
                let proj = m_dot(w, v);
                *w -= proj * v;
            }
        }
    };

    // Lanczos subspace size: bigger than `num_modes` for accuracy (the
    // extra dimensions are "scratch" that improve convergence of the
    // modes we keep), capped at the number of massive DOFs: every basis
    // vector lies in the range of `K^-1 * M`, which has that dimension, so no
    // larger M-orthonormal set exists.
    let subspace_size = (2 * num_modes + 8).min(massive);

    // Deterministic pseudo-random start vectors (xorshift64*). A uniform seed
    // such as all ones is orthogonal to every antisymmetric mode of a
    // symmetric model (the second mode of each repeated pair of a square
    // building, for example); the Krylov space it generates never contains
    // those modes, however large it grows.
    let mut rng_state: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut random_vector = || -> DVector<f64> {
        DVector::from_fn(n, |_, _| {
            rng_state ^= rng_state >> 12;
            rng_state ^= rng_state << 25;
            rng_state ^= rng_state >> 27;
            let bits = rng_state.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11;
            bits as f64 / (1u64 << 53) as f64 - 0.5
        })
    };
    // A fresh start vector, M-orthonormal to `basis`. It is pushed through
    // the operator first so it lies in the range of `K^-1 * M` (no arbitrary
    // content at massless DOFs). `None` once no new direction can be found.
    let mut fresh_vector = |basis: &[DVector<f64>]| -> Option<DVector<f64>> {
        for _ in 0..3 {
            let mut w = operator(&random_vector());
            let scale = m_norm(&w);
            if scale == 0.0 {
                continue;
            }
            orthogonalize(&mut w, basis);
            let norm = m_norm(&w);
            if norm > 1e-8 * scale {
                return Some(w / norm);
            }
        }
        None
    };

    // The basis `vectors` is M-orthonormal. `alpha[j]` is T's diagonal and
    // `beta[j]` couples `vectors[j]` to `vectors[j + 1]`. On breakdown (the
    // Krylov space of the current start vector is invariant: it holds only
    // some of the modes, e.g. one of each repeated pair) the recurrence
    // restarts from a fresh vector orthogonal to everything so far, and
    // `beta[j] = 0`: T becomes block tridiagonal, one block per Krylov space.
    let Some(first) = fresh_vector(&[]) else {
        return Err(AnalysisError::SingularSystem);
    };
    let mut vectors: Vec<DVector<f64>> = Vec::with_capacity(subspace_size);
    vectors.push(first);
    let mut alpha: Vec<f64> = Vec::with_capacity(subspace_size);
    let mut beta: Vec<f64> = Vec::with_capacity(subspace_size);
    let mut previous_beta = 0.0;

    loop {
        let j = vectors.len() - 1;
        let mut w = operator(&vectors[j]);
        let scale = m_norm(&w);
        if j > 0 {
            w -= previous_beta * &vectors[j - 1];
        }
        let alpha_j = m_dot(&w, &vectors[j]);
        w -= alpha_j * &vectors[j];
        orthogonalize(&mut w, &vectors);
        alpha.push(alpha_j);

        if vectors.len() == subspace_size {
            break;
        }
        let beta_j = m_norm(&w);
        if beta_j > 1e-10 * scale {
            beta.push(beta_j);
            vectors.push(w / beta_j);
            previous_beta = beta_j;
        } else {
            // `K^-1 * M` has rank `massive`, so a new direction must exist; finding none
            // means `K` is numerically singular (a mechanism) and swamps every solve.
            let Some(next) = fresh_vector(&vectors) else {
                return Err(AnalysisError::SingularSystem);
            };
            beta.push(0.0);
            vectors.push(next);
            previous_beta = 0.0;
        }
    }
    let built = vectors.len();

    let mut t = DMatrix::<f64>::zeros(built, built);
    for i in 0..built {
        t[(i, i)] = alpha[i];
    }
    for i in 0..built.saturating_sub(1) {
        t[(i, i + 1)] = beta[i];
        t[(i + 1, i)] = beta[i];
    }

    let eigen = SymmetricEigen::new(t);

    // Ritz values `theta` of `K^-1 * M` relate to the generalized problem's
    // `lambda = omega^2` via `lambda = 1/theta` (shift = 0). The largest
    // `theta` are the best-converged Lanczos results and correspond to the
    // smallest `lambda` — the lowest frequencies, which is what we want.
    // `K^-1 * M` is positive semi-definite; drop Ritz values that are zero to rounding.
    let theta_max = eigen.eigenvalues.iter().cloned().fold(0.0, f64::max);
    let mut modes: Vec<Mode> = (0..built)
        .filter(|&i| eigen.eigenvalues[i] > 1e-12 * theta_max)
        .map(|i| {
            let theta = eigen.eigenvalues[i];
            let y = eigen.eigenvectors.column(i);
            let mut shape = DVector::<f64>::zeros(n);
            for l in 0..built {
                shape += y[l] * &vectors[l];
            }
            // One inverse-iteration step, `x <- K^-1 M x / theta`, makes the massless DOFs the
            // exact static condensation of the massive ones (what OpenSees reports), and leaves
            // the massive ones unchanged for a converged mode. Then restore the unit M-norm.
            let mut shape = operator(&shape) / theta;
            let norm = m_norm(&shape);
            if norm > 0.0 {
                shape /= norm;
            }
            Mode {
                frequency: (1.0 / theta).sqrt(),
                shape,
            }
        })
        .collect();
    modes.sort_by(|a, b| a.frequency.partial_cmp(&b.frequency).unwrap());
    // Fewer positive Ritz values than requested modes, from a full subspace: `K` is
    // numerically singular, as above.
    if modes.len() < num_modes {
        return Err(AnalysisError::SingularSystem);
    }
    modes.truncate(num_modes);

    Ok(modes)
}
