//! The model's initial weights, as `run_inference` builds the networks after `pyro.set_rng_seed(1234)`
//! (docs/PLAN.md H1 step 4, H2 item 1): every `nn.Linear` draws its weight then its bias from torch's CPU
//! generator, in construction order; `BatchNorm1d` starts at weight 1, bias 0, running mean 0, running
//! variance 1, and draws nothing.
//!
//! Construction order (`vae/encoder.py`, `vae/decoder.py`, `vae/base.py`; z_dim 64, z_layers [512]):
//! 1. `EncodeZ`: Linear(G, 512); `loc_out` Linear(512, 64); `sig_out` Linear(512, 64);
//! 2. `EncodeNonZLatents`: `layer1` Linear(G + 4, 512); `layer2` Linear(516, 512); `layer3` Linear(516, 1);
//!    `eps_network` Linear(G + 4, 512), Linear(512, 512), Linear(512, 1);
//! 3. `Decoder`: `network.0` Linear(64, 512) (+ BatchNorm1d(512)); `network.1` Linear(512, G).

use crate::rng::TorchCpu;

/// One `nn.Linear`'s initial parameters.
#[derive(Clone, Debug)]
pub struct Linear {
    /// CellBender's name for it (the decoder's as in its `state_dict`).
    pub name: &'static str,
    pub in_features: usize,
    pub out_features: usize,
    /// `[out, in]`, row-major.
    pub weight: Vec<f32>,
    pub bias: Vec<f32>,
}

/// The layers in construction order, for `g` analysed genes.
pub fn layer_shapes(g: usize, z_dim: usize, hidden: usize) -> Vec<(&'static str, usize, usize)> {
    vec![
        ("encoder_z.network.0.layer.0", g, hidden),
        ("encoder_z.loc_out", hidden, z_dim),
        ("encoder_z.sig_out", hidden, z_dim),
        ("encoder_other.layer1", g + 4, 512),
        ("encoder_other.layer2", 4 + 512, 512),
        ("encoder_other.layer3", 4 + 512, 1),
        ("encoder_other.eps_network.0", g + 4, 512),
        ("encoder_other.eps_network.3", 512, 512),
        ("encoder_other.eps_network.6", 512, 1),
        ("decoder.network.0.layer.0", z_dim, hidden),
        ("decoder.network.1.layer.0", hidden, g),
    ]
}

/// Draws every layer's initial parameters from `rng` (seeded 1234 by the caller).
pub fn initial_weights(g: usize, rng: &mut TorchCpu, fma: bool) -> Vec<Linear> {
    layer_shapes(g, 64, 512)
        .into_iter()
        .map(|(name, i, o)| {
            let (weight, bias) = rng.linear(i, o, fma);
            Linear { name, in_features: i, out_features: o, weight, bias }
        })
        .collect()
}

/// torch's `get_rng_state()` for the CPU generator (`CPUGeneratorImplState`, 5056 bytes): the seed, `left`,
/// `seeded`, `next`, the 624 words as uint64, the cached normals (none here) and the float normal cache.
pub fn torch_state_bytes(rng: &TorchCpu) -> Vec<u8> {
    let mut b = vec![0u8; 5056];
    b[0..8].copy_from_slice(&rng.seed.to_le_bytes());
    // at::mt19937: after seeding left = 1, next = 0; after k >= 1 draws in the current block of 624,
    // left = 625 - k and next = k.
    let (left, next): (i32, u64) = if rng.mt.pos == 624 && rng.mt.key == crate::rng::Mt19937::new(rng.seed as u32).key { (1, 0) } else { (625 - rng.mt.pos as i32, rng.mt.pos as u64) };
    b[8..12].copy_from_slice(&left.to_le_bytes());
    b[12..16].copy_from_slice(&1i32.to_le_bytes());
    b[16..24].copy_from_slice(&next.to_le_bytes());
    for (i, &w) in rng.mt.key.iter().enumerate() {
        b[24 + 8 * i..32 + 8 * i].copy_from_slice(&(w as u64).to_le_bytes());
    }
    b
}
