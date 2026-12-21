use nalgebra::DVector;

/// Krylov-subspace acceleration of a stale-tangent Newton correction, as OpenSees'
/// `KrylovNewton::solveCurrentStep`/`leastSquares` (Carlson and Miller's accelerated modified Newton) does it.
///
/// Everything lives in the preconditioned space: the "residual" of iteration `k` is the raw correction
/// `r_k = J^-1 R(y_k)` solved against the stale tangent `J`, never the force residual itself. With the
/// subspace of the applied updates `v_0..v_{k-1}` and `Av_j = r_j - r_{j+1}` (how update `v_j` changed the
/// preconditioned residual), it solves the tall least-squares problem `min || Av c - r_k ||` and applies
/// `v_k = r_k + sum_j c_j (v_j - Av_j)`. The tangent is re-formed once the subspace holds more than
/// `max_dimension` updates (`dim > maxDimension` in OpenSees, so `max_dimension + 1` iterations per
/// factorization), and the convergence test sees the raw correction `r_k` (OpenSees' tests read the
/// system's solution vector, which the acceleration does not modify).
///
/// The least-squares problem is solved by Householder QR, as LAPACK's `dgels` (which OpenSees calls)
/// does; `k <= max_dimension` is small, so it is a few passes over `n`.
pub(crate) struct KrylovAccelerator {
    max_dimension: usize,
    /// Applied updates `v_j`.
    v: Vec<DVector<f64>>,
    /// `Av_j = r_j - r_{j+1}`; the last entry holds the latest `r_k` until the next one arrives.
    av: Vec<DVector<f64>>,
}

impl KrylovAccelerator {
    pub(crate) fn new(max_dimension: usize) -> Self {
        KrylovAccelerator {
            max_dimension,
            v: Vec::new(),
            av: Vec::new(),
        }
    }

    /// Whether the subspace holds more than `max_dimension` updates: the caller re-forms (and
    /// re-factors) the tangent and starts a fresh accelerator. A new step also starts from a fresh one
    /// (the previous step's subspace belongs to another tangent).
    pub(crate) fn should_refactor(&self) -> bool {
        self.v.len() > self.max_dimension
    }

    /// The update to apply for the raw correction `r` (`J^-1` times this iteration's residual).
    pub(crate) fn accelerate(&mut self, r: &DVector<f64>) -> DVector<f64> {
        // OpenSees caps the subspace at the number of equations (more columns could not be independent).
        self.max_dimension = self.max_dimension.min(r.len());
        let k = self.v.len();
        let mut update = r.clone();
        if k > 0 {
            // Av_{k-1} = r_{k-1} - r_k
            self.av[k - 1] -= r;
            let c = least_squares(&self.av, r);
            for (j, c_j) in c.into_iter().enumerate() {
                update.axpy(c_j, &self.v[j], 1.0);
                update.axpy(-c_j, &self.av[j], 1.0);
            }
        }
        self.v.push(update.clone());
        self.av.push(r.clone());
        update
    }
}

/// `argmin_c || A c - b ||` for the columns `a` (all of `b`'s length, `a.len()` small) by Householder QR.
/// A column with no component left after the reflections of the earlier ones gets `c_j = 0` (LAPACK's
/// `dgels` assumes full rank and would divide by zero there).
fn least_squares(a: &[DVector<f64>], b: &DVector<f64>) -> Vec<f64> {
    let k = a.len();
    let mut q: Vec<DVector<f64>> = a.to_vec();
    let mut rhs = b.clone();
    let mut r_diag = vec![0.0; k];
    let mut usable = vec![true; k];
    let n = b.len();
    for j in 0..k {
        if j >= n {
            usable[j] = false;
            continue;
        }
        // Reflect column j's tail (rows j..) onto e_j.
        let norm = q[j].rows(j, n - j).norm();
        if norm == 0.0 || !norm.is_finite() {
            usable[j] = false;
            continue;
        }
        let alpha = if q[j][j] > 0.0 { -norm } else { norm };
        // Householder vector u = x - alpha e_j, stored in place of column j's tail.
        q[j][j] -= alpha;
        let u_norm2 = q[j].rows(j, n - j).norm_squared();
        r_diag[j] = alpha;
        if u_norm2 == 0.0 {
            continue;
        }
        let (head, tail) = q.split_at_mut(j + 1);
        let u = head[j].rows(j, n - j);
        for col in tail.iter_mut() {
            let s = 2.0 * u.dot(&col.rows(j, n - j)) / u_norm2;
            col.rows_mut(j, n - j).axpy(-s, &u, 1.0);
        }
        let s = 2.0 * u.dot(&rhs.rows(j, n - j)) / u_norm2;
        rhs.rows_mut(j, n - j).axpy(-s, &u, 1.0);
    }
    // Back substitution on R c = (Q^T b)[..k]; R's diagonal is `r_diag`, its strict upper part is
    // q[col][row] for row < col.
    let mut c = vec![0.0; k];
    for j in (0..k).rev() {
        if !usable[j] {
            continue;
        }
        let mut s = rhs[j];
        for (col, c_col) in c.iter().enumerate().skip(j + 1) {
            s -= q[col][j] * c_col;
        }
        c[j] = s / r_diag[j];
        if !c[j].is_finite() {
            c[j] = 0.0;
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn least_squares_solves_an_overdetermined_system() {
        // Columns (1,1,1,1) and (0,1,2,3); b = 2 + 3 t exactly.
        let a = vec![
            DVector::from_vec(vec![1.0, 1.0, 1.0, 1.0]),
            DVector::from_vec(vec![0.0, 1.0, 2.0, 3.0]),
        ];
        let b = DVector::from_vec(vec![2.0, 5.0, 8.0, 11.0]);
        let c = least_squares(&a, &b);
        assert!(
            (c[0] - 2.0).abs() < 1e-12 && (c[1] - 3.0).abs() < 1e-12,
            "{c:?}"
        );
        // Noisy b: the normal-equations solution.
        let b = DVector::from_vec(vec![1.0, 2.0, 2.0, 4.0]);
        let c = least_squares(&a, &b);
        assert!(
            (c[0] - 0.9).abs() < 1e-12 && (c[1] - 0.9).abs() < 1e-12,
            "{c:?}"
        );
    }

    #[test]
    fn rank_deficient_column_is_skipped() {
        let a = vec![
            DVector::from_vec(vec![1.0, 0.0, 0.0]),
            DVector::from_vec(vec![2.0, 0.0, 0.0]),
        ];
        let b = DVector::from_vec(vec![3.0, 1.0, 0.0]);
        let c = least_squares(&a, &b);
        assert_eq!(c, vec![3.0, 0.0]);
    }

    #[test]
    fn more_columns_than_rows_does_not_index_past_the_end() {
        let a = vec![DVector::from_vec(vec![2.0]), DVector::from_vec(vec![1.0])];
        let c = least_squares(&a, &DVector::from_vec(vec![4.0]));
        assert_eq!(c, vec![2.0, 0.0]);
    }

    #[test]
    fn subspace_is_capped_at_the_number_of_equations() {
        let mut k = KrylovAccelerator::new(3);
        let r = DVector::from_vec(vec![1.0]);
        k.accelerate(&r);
        assert!(!k.should_refactor());
        k.accelerate(&r);
        assert!(k.should_refactor());
    }

    #[test]
    fn refactors_after_max_dimension_plus_one_updates() {
        let mut k = KrylovAccelerator::new(2);
        let r = DVector::from_vec(vec![1.0, 0.5]);
        for _ in 0..3 {
            assert!(!k.should_refactor());
            k.accelerate(&r);
        }
        assert!(k.should_refactor());
    }
}
