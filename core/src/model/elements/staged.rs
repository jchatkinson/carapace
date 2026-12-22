//! `Staged`: an element that joins the model part-way through an analysis (Perform-3D's `*BUILD`: outriggers left out of the
//! gravity analysis). Until `install`, it stiffens, loads and weighs nothing and has no equations of its own; from then on it
//! measures its nodes' displacements from where they were when it was installed, so it carries nothing of what came before.
//! Any element kind can be staged: every call is forwarded with its nodes seen through an overlay.

use super::{Element3, NodeView};
use crate::model::{Node3, Node3Id, SPATIAL_NDF, SPATIAL_NDIM};

type View<'a> = NodeView<'a, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>;

#[derive(Debug, Clone)]
pub struct Staged3 {
    pub element: Element3,
    /// Each node's displacement when installed (`nodes()` order); `None` while waiting.
    installed: Option<Vec<[f64; SPATIAL_NDF]>>,
}

impl Staged3 {
    pub fn new(element: Element3) -> Self {
        Staged3 {
            element,
            installed: None,
        }
    }

    pub fn is_installed(&self) -> bool {
        self.installed.is_some()
    }

    /// Installs the element at the current state; `false` when it already was.
    pub fn install(&mut self, nodes: &View<'_>) -> bool {
        if self.installed.is_some() {
            return false;
        }
        let ids = self.element.nodes();
        self.installed = Some(
            ids.as_slice()
                .iter()
                .map(|&id| nodes.get(id).displacement)
                .collect(),
        );
        true
    }

    /// The element's nodes as it sees them: displaced from their install state, or (while waiting) not displaced at all.
    fn overlay(&self, nodes: &View<'_>) -> Vec<(Node3Id, Node3)> {
        let ids = self.element.nodes();
        match &self.installed {
            Some(at) => nodes.shifted(ids.as_slice(), |k| at[k]),
            None => nodes.shifted(ids.as_slice(), |k| {
                nodes.get(ids.as_slice()[k]).displacement
            }),
        }
    }

    /// `f` on the element through its overlay.
    pub(super) fn seen<R>(&self, nodes: &View<'_>, f: impl FnOnce(&Element3, &View<'_>) -> R) -> R {
        let overlay = self.overlay(nodes);
        f(&self.element, &nodes.with_overlay(&overlay))
    }

    /// `f` on the element through its overlay, only once installed.
    pub(super) fn active<R>(
        &self,
        nodes: &View<'_>,
        f: impl FnOnce(&Element3, &View<'_>) -> R,
    ) -> Option<R> {
        self.installed.as_ref()?;
        Some(self.seen(nodes, f))
    }

    pub(super) fn active_mut<R>(
        &mut self,
        nodes: &View<'_>,
        f: impl FnOnce(&mut Element3, &View<'_>) -> R,
    ) -> Option<R> {
        self.installed.as_ref()?;
        let overlay = self.overlay(nodes);
        Some(f(&mut self.element, &nodes.with_overlay(&overlay)))
    }
}
