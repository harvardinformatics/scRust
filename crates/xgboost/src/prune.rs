//! The `prune` updater (`src/tree/updater_prune.cc`): a split whose two children are leaves is turned
//! back into a leaf when its loss change is below `min_split_loss` or it lies deeper than `max_depth`.
//! (With `min_split_loss = 0` ColMaker's splits all have a loss change above `kRtEps`, so nothing is
//! pruned on scDblFinder's path; ported for completeness.)

use crate::param::Params;
use crate::tree::RegTree;

fn need_prune(p: &Params, loss_chg: f64, depth: i32) -> bool {
    loss_chg < p.min_split_loss as f64 || (p.max_depth != 0 && depth > p.max_depth)
}

fn try_prune_leaf(p: &Params, tree: &mut RegTree, nid: i32, depth: i32, npruned: i32) -> i32 {
    if tree.node(nid).is_root() {
        return npruned;
    }
    let pid = tree.node(nid).parent();
    let s = *tree.stat(pid);
    let (left, right) = (tree.node(pid).left_child(), tree.node(pid).right_child());
    let balanced = tree.node(left).is_leaf() && right != crate::tree::INVALID && tree.node(right).is_leaf();
    if balanced && need_prune(p, s.loss_chg as f64, depth) {
        tree.change_to_leaf(pid, p.learning_rate * s.base_weight);
        try_prune_leaf(p, tree, pid, depth - 1, npruned + 2)
    } else {
        npruned
    }
}

/// `TreePruner::DoPrune`.
pub fn prune(p: &Params, tree: &mut RegTree) {
    let mut npruned = 0;
    let mut nid = 0;
    while (nid as usize) < tree.num_nodes() {
        if tree.node(nid).is_leaf() && !tree.node(nid).is_deleted() {
            let d = tree.depth(nid);
            npruned = try_prune_leaf(p, tree, nid, d, npruned);
        }
        nid += 1;
    }
}
