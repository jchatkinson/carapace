//! Threaded element loop for the pattern assembly (`parallel` feature, native only).
//!
//! Workers evaluate elements in chunks, each into its own flat arena of recorded contributions (no
//! per-element allocation); the arenas are then replayed into the real sink on the calling thread in element
//! order, with the same arithmetic as the serial `PatternSink::add`. The scatter order is unchanged, so the
//! assembled matrix and resistance are bit-identical to the serial loop for any thread count.

use crate::model::NodeKey;
use nalgebra::{SMatrix, SVector};
use rayon::prelude::*;
use slotmap::KeyData;

use super::*;

/// The patterns that contribute element loads, with their factors (`active_element_patterns`).
type ActivePatterns<'a, const NDOF: usize, NId, EId, EL> =
    [(f64, &'a LoadPattern<NDOF, NId, EId, EL>)];

/// Below this many elements the fork/join overhead outweighs the saving.
const MIN_ELEMENTS: usize = 256;
const CHUNK: usize = 128;

/// One chunk's recorded contributions: `n` dofs (as `(node ffi key, slot)`), then `n*n` stiffness entries
/// row-major, then `n` resistance entries, per contribution.
#[derive(Default)]
struct Arena {
    sizes: Vec<usize>,
    dofs: Vec<(u64, u8)>,
    values: Vec<f64>,
}

struct RecordSink<'a, const NDIM: usize, const NDOF: usize, NId, E>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    #[cfg_attr(not(debug_assertions), allow(dead_code))]
    domain: &'a Domain<NDIM, NDOF, NId, E>,
    arena: Arena,
}

impl<const NDIM: usize, const NDOF: usize, NId, E> TangentSink<NId>
    for RecordSink<'_, NDIM, NDOF, NId, E>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    fn add<const N: usize>(
        &mut self,
        dofs: &[DofRef<NId>; N],
        k: &SMatrix<f64, N, N>,
        r: &SVector<f64, N>,
    ) {
        #[cfg(debug_assertions)]
        self.domain.assert_declared(dofs, Some(k), r.as_slice());
        let arena = &mut self.arena;
        arena.sizes.push(N);
        arena.dofs.extend(
            dofs.iter()
                .map(|&(node, slot)| (node.data().as_ffi(), slot)),
        );
        for a in 0..N {
            for b in 0..N {
                arena.values.push(k[(a, b)]);
            }
        }
        arena.values.extend(r.iter().copied());
    }

    fn add_dyn(&mut self, dofs: &[DofRef<NId>], k: &[f64], r: &[f64]) {
        let n = dofs.len();
        assert_eq!(k.len(), n * n);
        assert_eq!(r.len(), n);
        #[cfg(debug_assertions)]
        self.domain.assert_declared_dyn(dofs, Some(k), r);
        let arena = &mut self.arena;
        arena.sizes.push(n);
        arena.dofs.extend(
            dofs.iter()
                .map(|&(node, slot)| (node.data().as_ffi(), slot)),
        );
        arena.values.extend_from_slice(k);
        arena.values.extend_from_slice(r);
    }
}

/// Fills `sink` from the elements on the configured pool. `Ok(false)` (nothing done) when the build is
/// serial, the model is small, or no pool is set. A chunk stops at its first failing element; the error
/// reported is the failure with the lowest element index over all chunks, which is the one the serial loop
/// would have stopped at, and `sink` is then left untouched.
pub(super) fn fill<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &Domain<NDIM, NDOF, NId, E>,
    active: &ActivePatterns<'_, NDOF, NId, E::Id, E::Load>,
    view: &NodeView<'_, NDIM, NDOF, NId>,
    sink: &mut PatternSink<'_, NDIM, NDOF, NId, E>,
) -> Result<bool, ElementError>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    let Some(pool) = crate::analysis::pool() else {
        return Ok(false);
    };
    if domain.elements.len() < MIN_ELEMENTS {
        return Ok(false);
    }
    let elements: Vec<(E::Id, &E)> = domain.elements.iter().collect();
    let arenas: Vec<Result<Arena, ElementError>> = pool.install(|| {
        elements
            .par_chunks(CHUNK)
            .enumerate()
            .map(|(chunk_index, chunk)| {
                let mut record = RecordSink {
                    domain,
                    arena: Arena::default(),
                };
                for (offset, &(id, element)) in chunk.iter().enumerate() {
                    let (load, cases) = effective_load(active, id);
                    element
                        .assemble_tangent_cases(view, load.as_ref(), &cases, &mut record)
                        .map_err(failed_at(chunk_index * CHUNK + offset))?;
                }
                Ok(record.arena)
            })
            .collect()
    });
    // Chunks are collected in element order, so the first `Err` is the lowest failing index.
    let arenas = arenas
        .into_iter()
        .collect::<Result<Vec<Arena>, ElementError>>()?;
    // Replay through the cached scatter map when it was built for this pattern and these contributions;
    // otherwise replay with lookups, then build the map for the next assembly.
    let cached = domain.scatter.get();
    match cached.filter(|map| map.matches(sink.pattern, &arenas)) {
        Some(map) => map.replay(&arenas, sink),
        None => {
            for arena in &arenas {
                let (mut at_dof, mut at_value) = (0, 0);
                for &n in &arena.sizes {
                    let dofs = arena_dofs::<NId>(&arena.dofs[at_dof..at_dof + n]);
                    let k = &arena.values[at_value..at_value + n * n];
                    let r = &arena.values[at_value + n * n..at_value + n * n + n];
                    sink.add_recorded(&dofs, k, r);
                    at_dof += n;
                    at_value += n * n + n;
                }
            }
            if sink.complete {
                if let Some(pattern) = domain
                    .pattern
                    .get()
                    .filter(|p| std::ptr::eq(&**p, sink.pattern))
                {
                    if let Some(map) = ScatterMap::build(domain, pattern, &arenas) {
                        domain.scatter.set(map);
                    }
                }
            }
        }
    }
    Ok(true)
}

impl<const NDIM: usize, const NDOF: usize, NId, E> PatternSink<'_, NDIM, NDOF, NId, E>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    /// `TangentSink::add` for a recorded contribution (`k` row-major `n x n`): same loops and the same
    /// floating-point expressions, so the result matches the serial path exactly.
    fn add_recorded(&mut self, dofs: &[DofRef<NId>], k: &[f64], r: &[f64]) {
        let n = dofs.len();
        assert_eq!(k.len(), n * n);
        assert_eq!(r.len(), n);
        for (a, &(node_a, slot_a)) in dofs.iter().enumerate() {
            for &(eq_a, coeff_a) in self.domain.dof_terms(node_a, slot_a as usize).iter() {
                self.resistance[eq_a] += coeff_a * r[a];
                for (b, &(node_b, slot_b)) in dofs.iter().enumerate() {
                    for &(eq_b, coeff_b) in self.domain.dof_terms(node_b, slot_b as usize).iter() {
                        match self.pattern.position(eq_a, eq_b) {
                            Some(at) => self.values[at] += coeff_a * coeff_b * k[a * n + b],
                            None => self.complete = false,
                        }
                    }
                }
            }
        }
    }
}

/// `Domain::commit`'s element loop on the configured pool. Each element commits only its own state from the
/// (shared, read-only) node view, so the result is identical to the serial loop. Every element stages before any
/// commits; `Err` is the failure with the lowest element index, with nothing committed. `Ok(false)` (nothing
/// done) when the model is small or no pool is set.
pub(super) fn commit<const NDIM: usize, const NDOF: usize, NId, E>(
    elements: &mut slotmap::SlotMap<E::Id, E>,
    active: &ActivePatterns<'_, NDOF, NId, E::Id, E::Load>,
    view: &NodeView<'_, NDIM, NDOF, NId>,
) -> Result<bool, ElementError>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    let Some(pool) = crate::analysis::pool() else {
        return Ok(false);
    };
    if elements.len() < MIN_ELEMENTS {
        return Ok(false);
    }
    let mut all: Vec<(E::Id, &mut E)> = elements.iter_mut().collect();
    let staged: Vec<Result<(), ElementError>> = pool.install(|| {
        all.par_chunks_mut(CHUNK)
            .enumerate()
            .map(|(chunk_index, chunk)| {
                for (offset, (id, element)) in chunk.iter_mut().enumerate() {
                    let load = effective_element_load(active, *id);
                    element
                        .stage_commit(view, load.as_ref())
                        .map_err(failed_at(chunk_index * CHUNK + offset))?;
                }
                Ok(())
            })
            .collect()
    });
    staged.into_iter().collect::<Result<(), _>>()?;
    pool.install(|| {
        all.par_chunks_mut(CHUNK).for_each(|chunk| {
            for (id, element) in chunk.iter_mut() {
                let (load, cases) = effective_load(active, *id);
                element.commit_cases(view, load.as_ref(), &cases);
            }
        })
    });
    Ok(true)
}

fn arena_dofs<NId: NodeKey>(dofs: &[(u64, u8)]) -> Vec<DofRef<NId>> {
    dofs.iter()
        .map(|&(key, slot)| (NId::from(KeyData::from_ffi(key)), slot))
        .collect()
}

/// Where every recorded contribution lands in the pattern, in replay order: for each contribution, the number
/// of its `a`-terms (`a_counts`), then those terms `(equation, coefficient, a, number of k-terms)`, each owning
/// the next run of k-terms `(value position, coeff_a * coeff_b, b)`. Valid for one pattern (held, so its address is not reused) and one sequence of
/// contribution DOFs (`sizes`, `dofs`), checked before each use. Replaying it performs the same additions, in
/// the same order and with the same products, as `PatternSink::add_recorded`, without the per-entry lookups.
pub(super) struct ScatterMap {
    pattern: Arc<StiffnessPattern>,
    sizes: Vec<usize>,
    dofs: Vec<(u64, u8)>,
    a_counts: Vec<u32>,
    a_terms: Vec<(u32, f64, u32, u32)>,
    k_terms: Vec<(u32, f64, u32)>,
}

impl ScatterMap {
    fn build<const NDIM: usize, const NDOF: usize, NId, E>(
        domain: &Domain<NDIM, NDOF, NId, E>,
        pattern: Arc<StiffnessPattern>,
        arenas: &[Arena],
    ) -> Option<Self>
    where
        NId: NodeKey,
        E: ElementOps<NDIM, NDOF, NId>,
    {
        let narrow = |v: usize| u32::try_from(v).ok();
        let (mut sizes, mut all_dofs) = (Vec::new(), Vec::new());
        let (mut a_counts, mut a_terms, mut k_terms) = (Vec::new(), Vec::new(), Vec::new());
        for arena in arenas {
            let mut at_dof = 0;
            for &n in &arena.sizes {
                let dofs = arena_dofs::<NId>(&arena.dofs[at_dof..at_dof + n]);
                let a_first = a_terms.len();
                for (a, &(node_a, slot_a)) in dofs.iter().enumerate() {
                    for &(eq_a, coeff_a) in domain.dof_terms(node_a, slot_a as usize).iter() {
                        let first = k_terms.len();
                        for (b, &(node_b, slot_b)) in dofs.iter().enumerate() {
                            for &(eq_b, coeff_b) in domain.dof_terms(node_b, slot_b as usize).iter()
                            {
                                k_terms.push((
                                    narrow(pattern.position(eq_a, eq_b)?)?,
                                    coeff_a * coeff_b,
                                    narrow(b)?,
                                ));
                            }
                        }
                        a_terms.push((
                            narrow(eq_a)?,
                            coeff_a,
                            narrow(a)?,
                            narrow(k_terms.len() - first)?,
                        ));
                    }
                }
                a_counts.push(narrow(a_terms.len() - a_first)?);
                sizes.push(n);
                all_dofs.extend_from_slice(&arena.dofs[at_dof..at_dof + n]);
                at_dof += n;
            }
        }
        Some(ScatterMap {
            pattern,
            sizes,
            dofs: all_dofs,
            a_counts,
            a_terms,
            k_terms,
        })
    }

    fn matches(&self, pattern: &StiffnessPattern, arenas: &[Arena]) -> bool {
        if !std::ptr::eq(&*self.pattern, pattern) {
            return false;
        }
        let (mut at_size, mut at_dof) = (0, 0);
        for arena in arenas {
            let (ns, nd) = (arena.sizes.len(), arena.dofs.len());
            if self.sizes.get(at_size..at_size + ns) != Some(&arena.sizes[..])
                || self.dofs.get(at_dof..at_dof + nd) != Some(&arena.dofs[..])
            {
                return false;
            }
            at_size += ns;
            at_dof += nd;
        }
        at_size == self.sizes.len()
    }

    fn replay<const NDIM: usize, const NDOF: usize, NId, E>(
        &self,
        arenas: &[Arena],
        sink: &mut PatternSink<'_, NDIM, NDOF, NId, E>,
    ) where
        NId: NodeKey,
        E: ElementOps<NDIM, NDOF, NId>,
    {
        let values = &mut sink.values;
        let resistance = &mut sink.resistance;
        let (mut counts, mut at_a, mut at_k) = (self.a_counts.iter(), 0, 0);
        for arena in arenas {
            let mut at_value = 0;
            for &n in &arena.sizes {
                let k = &arena.values[at_value..at_value + n * n];
                let r = &arena.values[at_value + n * n..at_value + n * n + n];
                let count = *counts.next().expect("matched map") as usize;
                for &(eq_a, coeff_a, a, k_count) in &self.a_terms[at_a..at_a + count] {
                    let a = a as usize;
                    resistance[eq_a as usize] += coeff_a * r[a];
                    for &(at, coeff_ab, b) in &self.k_terms[at_k..at_k + k_count as usize] {
                        values[at as usize] += coeff_ab * k[a * n + b as usize];
                    }
                    at_k += k_count as usize;
                }
                at_a += count;
                at_value += n * n + n;
            }
        }
    }
}

/// `Domain`'s shared, replaceable `ScatterMap` (like `PatternCache`).
#[derive(Default)]
pub(super) struct ScatterCache(Mutex<Option<Arc<ScatterMap>>>);

impl ScatterCache {
    pub(super) fn get(&self) -> Option<Arc<ScatterMap>> {
        self.0.lock().expect("scatter map cache poisoned").clone()
    }

    fn set(&self, map: ScatterMap) {
        *self.0.lock().expect("scatter map cache poisoned") = Some(Arc::new(map));
    }

    pub(super) fn clear(&mut self) {
        *self.0.get_mut().expect("scatter map cache poisoned") = None;
    }
}

impl std::fmt::Debug for ScatterCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("ScatterCache")
    }
}

impl Clone for ScatterCache {
    fn clone(&self) -> Self {
        ScatterCache(Mutex::new(self.get()))
    }
}

/// Records only the resistance of each contribution: `n` dofs, then `n` values.
#[derive(Default)]
struct ResistanceArena {
    sizes: Vec<usize>,
    dofs: Vec<(u64, u8)>,
    values: Vec<f64>,
}

impl<NId: NodeKey> TangentSink<NId> for ResistanceArena {
    const TANGENT: bool = false;

    fn add<const N: usize>(
        &mut self,
        dofs: &[DofRef<NId>; N],
        _k: &SMatrix<f64, N, N>,
        r: &SVector<f64, N>,
    ) {
        self.sizes.push(N);
        self.dofs.extend(
            dofs.iter()
                .map(|&(node, slot)| (node.data().as_ffi(), slot)),
        );
        self.values.extend(r.iter().copied());
    }

    fn add_dyn(&mut self, dofs: &[DofRef<NId>], _k: &[f64], r: &[f64]) {
        assert_eq!(dofs.len(), r.len());
        self.sizes.push(dofs.len());
        self.dofs.extend(
            dofs.iter()
                .map(|&(node, slot)| (node.data().as_ffi(), slot)),
        );
        self.values.extend_from_slice(r);
    }
}

/// `Domain::reactions_all`'s element loop on the configured pool: elements are evaluated in chunks, then their
/// resistances are added into `totals` on the calling thread in element order, with `AccumulateDofs`'s
/// arithmetic (sign 1), so the totals are bit-identical to the serial loop. `Err` as `fill`, `totals` untouched.
/// `Ok(false)` (nothing done) when the model is small or no pool is set.
pub(super) fn accumulate_resistance<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &Domain<NDIM, NDOF, NId, E>,
    active: &ActivePatterns<'_, NDOF, NId, E::Id, E::Load>,
    view: &NodeView<'_, NDIM, NDOF, NId>,
    totals: &mut slotmap::SecondaryMap<NId, [f64; NDOF]>,
) -> Result<bool, ElementError>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    let Some(pool) = crate::analysis::pool() else {
        return Ok(false);
    };
    if domain.elements.len() < MIN_ELEMENTS {
        return Ok(false);
    }
    let elements: Vec<(E::Id, &E)> = domain.elements.iter().collect();
    let arenas: Vec<Result<ResistanceArena, ElementError>> = pool.install(|| {
        elements
            .par_chunks(CHUNK)
            .enumerate()
            .map(|(chunk_index, chunk)| {
                let mut arena = ResistanceArena::default();
                for (offset, &(id, element)) in chunk.iter().enumerate() {
                    let (load, cases) = effective_load(active, id);
                    element
                        .assemble_tangent_cases(view, load.as_ref(), &cases, &mut arena)
                        .map_err(failed_at(chunk_index * CHUNK + offset))?;
                }
                Ok(arena)
            })
            .collect()
    });
    let arenas = arenas
        .into_iter()
        .collect::<Result<Vec<ResistanceArena>, ElementError>>()?;
    let sign = 1.0;
    for arena in &arenas {
        let mut at = 0;
        for &n in &arena.sizes {
            for a in 0..n {
                let (key, slot) = arena.dofs[at + a];
                if let Some(total) = totals.get_mut(NId::from(KeyData::from_ffi(key))) {
                    total[slot as usize] += sign * arena.values[at + a];
                }
            }
            at += n;
        }
    }
    Ok(true)
}

/// `f` over `ids` on the configured pool, results in `ids` order. `None` (nothing done) when there are few
/// ids or no pool is set.
pub(super) fn map_elements<Id: Copy + Send + Sync, T: Send>(
    ids: &[Id],
    f: impl Fn(Id) -> T + Send + Sync,
) -> Option<Vec<T>> {
    let pool = crate::analysis::pool()?;
    if ids.len() < MIN_ELEMENTS {
        return None;
    }
    Some(pool.install(|| {
        ids.par_chunks(CHUNK)
            .flat_map_iter(|chunk| chunk.iter().map(|&id| f(id)))
            .collect()
    }))
}
