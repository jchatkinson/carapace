//! Pre-flight checks (`docs/input-format.md` § Pre-flight): model features that often defeat nonlinear convergence,
//! found once at decode and reported as warnings with the rows they name (`ModelOutput::warnings`), plus the nodes
//! staged stages install (`ModelOutput::install_state`). Nothing here changes the model or costs run time.

use std::collections::{HashMap, HashSet};

use carapace_core::model::{Domain, ElementOps, NodeKey};

use super::materials::MaterialSpec;
use super::model_output::{InstallState, PreflightWarning};
use super::tables::ElementKind;
use super::CarapaceInputV1;

/// What the checks need from the wire payload, taken before decoding consumes it.
pub(super) struct WireFacts {
    /// Materials with an exactly flat post-yield branch: `(row, why)`.
    flat_materials: Vec<(u32, &'static str)>,
    /// Zero-length rows with an elastic material along a global axis: `(row, dof, stiffness)`.
    penalties: Vec<(u32, usize, f64)>,
    /// Rows of nodes given a nodal mass.
    massed_nodes: HashSet<u32>,
    transient: bool,
}

/// A spring at least this many times stiffer than everything else on its DOF is a penalty spring.
const PENALTY_RATIO: f64 = 1e4;

impl WireFacts {
    pub(super) fn of(input: &CarapaceInputV1) -> Self {
        let flat_materials = input
            .materials
            .iter()
            .enumerate()
            .filter_map(|(row, m)| flat_branch(m).map(|why| (row as u32, why)))
            .collect();
        let oriented: HashSet<u32> = input.zero_lengths.orient.iter().map(|o| o.row).collect();
        let penalties = input
            .zero_lengths
            .materials
            .iter()
            .filter(|(row, _, _)| !oriented.contains(row))
            .filter_map(
                |&(row, dof, material)| match input.materials.get(material as usize) {
                    Some(MaterialSpec::Elastic { e }) if *e > 0.0 => Some((row, dof as usize, *e)),
                    _ => None,
                },
            )
            .collect();
        let ndf = if input.header.ndm == 2 { 3 } else { 6 };
        let massed_nodes = input
            .nodes
            .mass_node_index
            .iter()
            .enumerate()
            .filter(|(k, _)| {
                input
                    .nodes
                    .mass
                    .get(k * ndf..(k + 1) * ndf)
                    .is_some_and(|m| m.iter().any(|v| *v != 0.0))
            })
            .map(|(_, &node)| node)
            .collect();
        let transient = input
            .sequence
            .stages
            .iter()
            .any(|s| matches!(s, super::sequence::StageSpec::Transient { .. }));
        WireFacts {
            flat_materials,
            penalties,
            massed_nodes,
            transient,
        }
    }
}

/// Why a material's post-yield branch is exactly flat, if it is.
fn flat_branch(m: &MaterialSpec) -> Option<&'static str> {
    match m {
        MaterialSpec::ElasticPp { .. } => Some("elastic-perfectly-plastic"),
        MaterialSpec::Steel01 { b, .. } if *b == 0.0 => Some("Steel01 with b = 0"),
        MaterialSpec::Hysteretic {
            mom1p,
            mom2p,
            mom3p,
            mom1n,
            mom2n,
            mom3n,
            ..
        } if mom2p == mom1p || mom3p == mom2p || mom2n == mom1n || mom3n == mom2n => {
            Some("Hysteretic envelope with equal moments")
        }
        MaterialSpec::HystereticSm {
            pos_env, neg_env, ..
        } if [pos_env, neg_env]
            .iter()
            .any(|env| env.windows(2).any(|w| w[0][0] == w[1][0])) =>
        {
            Some("HystereticSM envelope with equal stresses")
        }
        _ => None,
    }
}

/// Runs the checks on the decoded domain. `node_ids` in `nodes` table order; `locations` each element's `(kind, row)`;
/// `install_stage` the first `installStaged` stage, if any.
pub(super) fn check<const NDIM: usize, const NDOF: usize, NId, E>(
    facts: &WireFacts,
    domain: &Domain<NDIM, NDOF, NId, E>,
    node_ids: &[NId],
    locations: &HashMap<E::Id, (ElementKind, u32)>,
    install_stage: Option<u32>,
) -> (Vec<PreflightWarning>, Vec<InstallState>)
where
    NId: NodeKey + Copy,
    E: ElementOps<NDIM, NDOF, NId> + Clone,
    E::Load: Clone,
{
    let row_of: HashMap<NId, u32> = node_ids
        .iter()
        .enumerate()
        .map(|(i, &n)| (n, i as u32))
        .collect();
    // Per node: (active elements, nonlinear active elements, zero-length active elements, waiting elements).
    let mut touch: HashMap<NId, [u32; 4]> = HashMap::new();
    let mut waiting_zl: Vec<(E::Id, NId, NId)> = Vec::new();
    let mut zero_lengths: Vec<E::Id> = Vec::new();
    let probed: HashSet<E::Id> = domain.probed_elements().into_iter().collect();
    for (id, element) in domain.elements() {
        let nodes = element.nodes();
        let nodes = nodes.as_slice();
        let waiting = domain.element_waiting(id);
        let zl = matches!(locations.get(&id), Some((ElementKind::ZeroLength, _)));
        for &n in nodes {
            let t = touch.entry(n).or_default();
            if waiting {
                t[3] += 1;
            } else {
                t[0] += 1;
                t[1] += u32::from(probed.contains(&id));
                t[2] += u32::from(zl);
            }
        }
        if zl && nodes.len() == 2 {
            if waiting {
                waiting_zl.push((id, nodes[0], nodes[1]));
            } else {
                zero_lengths.push(id);
            }
        }
    }
    let staged_only = |n: &NId| touch.get(n).is_some_and(|t| t[0] == 0 && t[3] > 0);
    let masses = domain.lumped_masses_all();
    let massless = |n: NId| masses.get(n).is_none_or(|m| m.iter().all(|v| *v == 0.0));
    let free = |n: NId| (0..NDOF).any(|dof| domain.equation_of(n, dof).is_some());
    let mut warnings = Vec::new();

    // Install state: nodes only staged elements touch, with the node a waiting zero-length ties them to.
    let mut install = Vec::new();
    if let Some(stage) = install_stage {
        let mut partner: HashMap<NId, NId> = HashMap::new();
        for &(_, a, b) in &waiting_zl {
            if staged_only(&a) && !staged_only(&b) {
                partner.entry(a).or_insert(b);
            } else if staged_only(&b) && !staged_only(&a) {
                partner.entry(b).or_insert(a);
            }
        }
        for (row, &n) in node_ids.iter().enumerate() {
            if staged_only(&n) {
                install.push(InstallState {
                    node: row as u32,
                    stage,
                    partner: partner.get(&n).and_then(|p| row_of.get(p).copied()),
                });
            }
        }
    }

    // Staged-only nodes with a nodal mass: the mass makes them active before their elements exist.
    let staged_massed: Vec<u32> = node_ids
        .iter()
        .enumerate()
        .filter(|(row, n)| staged_only(n) && facts.massed_nodes.contains(&(*row as u32)))
        .map(|(row, _)| row as u32)
        .collect();
    if !staged_massed.is_empty() {
        warnings.push(PreflightWarning {
            kind: "stagedNodeMass".into(),
            message: format!(
                "{} node(s) that only staged elements reach carry a nodal mass: the mass activates them before their \
                 elements are installed, so the stages before the install are singular. Move the mass to the elements \
                 or to a node that is active from the start.",
                staged_massed.len()
            ),
            nodes: staged_massed,
            elements: Vec::new(),
            materials: Vec::new(),
        });
    }

    if facts.transient {
        // Massless free nodes that only nonlinear elements hold: a yielded or flat element leaves them with no
        // stiffness and no inertia to bound the correction.
        let nodes: Vec<u32> = node_ids
            .iter()
            .enumerate()
            .filter(|(_, &n)| {
                let t = touch.get(&n).copied().unwrap_or_default();
                t[0] > 0 && t[1] == t[0] && massless(n) && free(n)
            })
            .map(|(row, _)| row as u32)
            .collect();
        if !nodes.is_empty() {
            warnings.push(PreflightWarning {
                kind: "masslessNonlinear".into(),
                message: format!(
                    "{} massless node(s) are held only by nonlinear elements: once those yield on a flat branch the node \
                     has neither stiffness nor mass, and Newton's corrections there are unbounded. A small mass or a \
                     little post-yield stiffness helps.",
                    nodes.len()
                ),
                nodes,
                elements: Vec::new(),
                materials: Vec::new(),
            });
        }
        // Zero-length springs between two massless nodes, one of which only springs reach.
        let floating: Vec<(ElementKind, u32)> = zero_lengths
            .iter()
            .filter_map(|&id| {
                let nodes = domain.element(id).nodes();
                let [a, b] = [nodes.as_slice()[0], nodes.as_slice()[1]];
                let springs_only = |n: NId| touch.get(&n).is_some_and(|t| t[0] == t[2]);
                (massless(a) && massless(b) && (springs_only(a) || springs_only(b)))
                    .then(|| locations.get(&id).copied())
                    .flatten()
            })
            .collect();
        if !floating.is_empty() {
            warnings.push(PreflightWarning {
                kind: "masslessSpringPair".into(),
                message: format!(
                    "{} zero-length spring(s) join two massless nodes, one of which only springs reach: if a spring \
                     yields, that node floats. Tie it with equalDOF where the spring is meant to be rigid, or give it a \
                     small mass.",
                    floating.len()
                ),
                nodes: Vec::new(),
                elements: floating,
                materials: Vec::new(),
            });
        }
    }

    // Penalty springs far stiffer than everything else on their DOF.
    if !facts.penalties.is_empty() {
        // Without a tangent there is nothing to compare; the stage about to start reports why (`ElementFailed`).
        let diagonal = domain.tangent_diagonal().ok();
        let zl_of: HashMap<u32, E::Id> = locations
            .iter()
            .filter(|(_, (kind, _))| *kind == ElementKind::ZeroLength)
            .map(|(&id, &(_, row))| (row, id))
            .collect();
        let mut rows: Vec<u32> = Vec::new();
        for &(row, dof, k) in &facts.penalties {
            let Some(&id) = zl_of.get(&row) else { continue };
            if domain.element_waiting(id) {
                continue;
            }
            let nodes = domain.element(id).nodes();
            let stiff = nodes.as_slice().iter().any(|&n| {
                let eq = domain.equation_of(n, dof);
                eq.zip(diagonal.as_ref()).is_some_and(|(eq, diagonal)| {
                    let rest = diagonal[eq] - k;
                    rest > 0.0 && k > PENALTY_RATIO * rest
                })
            });
            if stiff && rows.last() != Some(&row) {
                rows.push(row);
            }
        }
        if !rows.is_empty() {
            warnings.push(PreflightWarning {
                kind: "penaltySpring".into(),
                message: format!(
                    "{} zero-length spring(s) are more than {PENALTY_RATIO:.0e} times stiffer than everything else on their \
                     DOF: their penalty stiffness dominates the tangent and slows or stalls convergence. equalDOF does \
                     the same exactly.",
                    rows.len()
                ),
                nodes: Vec::new(),
                elements: rows.into_iter().map(|r| (ElementKind::ZeroLength, r)).collect(),
                materials: Vec::new(),
            });
        }
    }

    if !facts.flat_materials.is_empty() {
        let why: Vec<&str> = facts
            .flat_materials
            .iter()
            .map(|(_, w)| *w)
            .collect::<HashSet<_>>()
            .into_iter()
            .collect();
        warnings.push(PreflightWarning {
            kind: "flatBranch".into(),
            message: format!(
                "{} material(s) have an exactly flat post-yield branch ({}): the tangent there is zero, so a DOF that \
                 only they hold has no stiffness once they yield. A small hardening ratio converges far better.",
                facts.flat_materials.len(),
                why.join(", ")
            ),
            nodes: Vec::new(),
            elements: Vec::new(),
            materials: facts.flat_materials.iter().map(|(row, _)| *row).collect(),
        });
    }
    (warnings, install)
}
