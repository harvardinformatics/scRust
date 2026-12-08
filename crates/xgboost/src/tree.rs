//! `RegTree` with one target (`include/xgboost/tree_model.h`, `src/tree/tree_model.cc`): the nodes as
//! xgboost stores them (the parent with the left-child bit, the children, the split index with the
//! default-left bit, the split condition or leaf value), their statistics, and the deleted nodes.

/// `RegTree::kInvalidNodeId`.
pub const INVALID: i32 = -1;
/// `kDeletedNodeMarker`.
pub const DELETED: u32 = u32::MAX;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Node {
    parent: i32,
    cleft: i32,
    cright: i32,
    sindex: u32,
    /// `info_`: the leaf value or the split condition
    value: f32,
}

impl Node {
    fn new() -> Node {
        // Node() then SetLeaf(0.0f), SetParent(kInvalidNodeId)
        let mut n = Node { parent: INVALID, cleft: INVALID, cright: INVALID, sindex: 0, value: 0.0 };
        n.set_leaf(0.0, INVALID);
        n.set_parent(INVALID, true);
        n
    }
    pub fn left_child(&self) -> i32 {
        self.cleft
    }
    pub fn right_child(&self) -> i32 {
        self.cright
    }
    pub fn default_left(&self) -> bool {
        self.sindex >> 31 != 0
    }
    pub fn default_child(&self) -> i32 {
        if self.default_left() {
            self.cleft
        } else {
            self.cright
        }
    }
    pub fn split_index(&self) -> u32 {
        self.sindex & ((1u32 << 31) - 1)
    }
    pub fn is_leaf(&self) -> bool {
        self.cleft == INVALID
    }
    pub fn leaf_value(&self) -> f32 {
        self.value
    }
    pub fn split_cond(&self) -> f32 {
        self.value
    }
    /// `Parent()`: the parent without the left-child bit (2^31 - 1 for the root).
    pub fn parent(&self) -> i32 {
        (self.parent as u32 & ((1u32 << 31) - 1)) as i32
    }
    pub fn is_deleted(&self) -> bool {
        self.sindex == DELETED
    }
    pub fn is_root(&self) -> bool {
        self.parent == INVALID
    }
    fn set_split(&mut self, split_index: u32, cond: f32, default_left: bool) {
        let mut s = split_index;
        if default_left {
            s |= 1u32 << 31;
        }
        self.sindex = s;
        self.value = cond;
    }
    fn set_leaf(&mut self, value: f32, right: i32) {
        self.value = value;
        self.cleft = INVALID;
        self.cright = right;
    }
    fn set_parent(&mut self, pidx: i32, is_left_child: bool) {
        let mut p = pidx as u32;
        if is_left_child {
            p |= 1u32 << 31;
        }
        self.parent = p as i32;
    }
}

/// `RTreeNodeStat`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Stat {
    pub loss_chg: f32,
    pub sum_hess: f32,
    pub base_weight: f32,
}

#[derive(Debug, Clone, PartialEq)]
pub struct RegTree {
    nodes: Vec<Node>,
    stats: Vec<Stat>,
    deleted: Vec<i32>,
}

impl Default for RegTree {
    fn default() -> Self {
        RegTree::new()
    }
}

impl RegTree {
    /// A tree of one leaf (`param_.num_nodes = 1`).
    pub fn new() -> RegTree {
        RegTree { nodes: vec![Node::new()], stats: vec![Stat::default()], deleted: Vec::new() }
    }
    pub fn num_nodes(&self) -> usize {
        self.nodes.len()
    }
    pub fn num_deleted(&self) -> usize {
        self.deleted.len()
    }
    pub fn node(&self, nid: i32) -> &Node {
        &self.nodes[nid as usize]
    }
    pub fn stat(&self, nid: i32) -> &Stat {
        &self.stats[nid as usize]
    }
    pub fn stat_mut(&mut self, nid: i32) -> &mut Stat {
        &mut self.stats[nid as usize]
    }
    /// `GetDepth`.
    pub fn depth(&self, mut nid: i32) -> i32 {
        let mut d = 0;
        while !self.nodes[nid as usize].is_root() {
            nid = self.nodes[nid as usize].parent();
            d += 1;
        }
        d
    }
    fn alloc_node(&mut self) -> i32 {
        if let Some(nid) = self.deleted.pop() {
            self.nodes[nid as usize].sindex = 0; // Reuse()
            return nid;
        }
        self.nodes.push(Node { parent: INVALID, cleft: INVALID, cright: INVALID, sindex: 0, value: 0.0 });
        self.stats.push(Stat::default());
        (self.nodes.len() - 1) as i32
    }
    fn delete_node(&mut self, nid: i32) {
        let pid = self.nodes[nid as usize].parent();
        if nid == self.nodes[pid as usize].cleft {
            self.nodes[pid as usize].cleft = INVALID;
        } else {
            self.nodes[pid as usize].cright = INVALID;
        }
        self.deleted.push(nid);
        self.nodes[nid as usize].sindex = DELETED;
    }

    /// `ExpandNode` (one target).
    #[allow(clippy::too_many_arguments)]
    pub fn expand_node(
        &mut self,
        nid: i32,
        split_index: u32,
        split_value: f32,
        default_left: bool,
        base_weight: f32,
        left_leaf_weight: f32,
        right_leaf_weight: f32,
        loss_change: f32,
        sum_hess: f32,
        left_sum: f32,
        right_sum: f32,
        leaf_right_child: i32,
    ) {
        let pleft = self.alloc_node();
        let pright = self.alloc_node();
        let n = &mut self.nodes[nid as usize];
        assert!(n.is_leaf());
        n.cleft = pleft;
        n.cright = pright;
        n.set_split(split_index, split_value, default_left);
        self.nodes[pleft as usize].set_parent(nid, true);
        self.nodes[pright as usize].set_parent(nid, false);
        self.nodes[pleft as usize].set_leaf(left_leaf_weight, leaf_right_child);
        self.nodes[pright as usize].set_leaf(right_leaf_weight, leaf_right_child);
        self.stats[nid as usize] = Stat { loss_chg: loss_change, sum_hess, base_weight };
        self.stats[pleft as usize] = Stat { loss_chg: 0.0, sum_hess: left_sum, base_weight: left_leaf_weight };
        self.stats[pright as usize] = Stat { loss_chg: 0.0, sum_hess: right_sum, base_weight: right_leaf_weight };
    }

    /// `(*tree)[nid].SetLeaf(value)` (the right child set to -1).
    pub fn set_leaf(&mut self, nid: i32, value: f32) {
        self.nodes[nid as usize].set_leaf(value, INVALID);
    }

    /// `ChangeToLeaf`: delete both (leaf) children, then `SetLeaf(value)`.
    pub fn change_to_leaf(&mut self, nid: i32, value: f32) {
        let (l, r) = (self.nodes[nid as usize].cleft, self.nodes[nid as usize].cright);
        assert!(self.nodes[l as usize].is_leaf() && self.nodes[r as usize].is_leaf());
        self.delete_node(l);
        self.delete_node(r);
        self.nodes[nid as usize].set_leaf(value, INVALID);
    }

    /// The leaf a row reaches (`fvec[j]` NaN where missing): `fvalue < split_cond` goes left, a missing
    /// value to the default child (`predict_fn.h`'s `GetNextNode`).
    pub fn leaf_of(&self, fvec: &[f32]) -> i32 {
        let mut nid = 0i32;
        loop {
            let n = &self.nodes[nid as usize];
            if n.is_leaf() {
                return nid;
            }
            let f = fvec[n.split_index() as usize];
            nid = if f.is_nan() { n.default_child() } else { n.cleft + !(f < n.value) as i32 };
        }
    }

    /// The arrays of the JSON model (`RegTree::SaveModel`), for the checks: per node, in node order.
    pub fn arrays(&self) -> TreeArrays {
        TreeArrays {
            left_children: self.nodes.iter().map(|n| n.cleft).collect(),
            right_children: self.nodes.iter().map(|n| n.cright).collect(),
            parents: self.nodes.iter().map(|n| n.parent()).collect(),
            split_indices: self.nodes.iter().map(|n| n.split_index() as i64).collect(),
            split_conditions: self.nodes.iter().map(|n| n.value).collect(),
            default_left: self.nodes.iter().map(|n| n.default_left()).collect(),
            base_weights: self.stats.iter().map(|s| s.base_weight).collect(),
            loss_changes: self.stats.iter().map(|s| s.loss_chg).collect(),
            sum_hessian: self.stats.iter().map(|s| s.sum_hess).collect(),
            num_deleted: self.deleted.len(),
        }
    }
}

/// A tree as the JSON model writes it.
#[derive(Debug, Clone, PartialEq)]
pub struct TreeArrays {
    pub left_children: Vec<i32>,
    pub right_children: Vec<i32>,
    pub parents: Vec<i32>,
    pub split_indices: Vec<i64>,
    pub split_conditions: Vec<f32>,
    pub default_left: Vec<bool>,
    pub base_weights: Vec<f32>,
    pub loss_changes: Vec<f32>,
    pub sum_hessian: Vec<f32>,
    pub num_deleted: usize,
}
