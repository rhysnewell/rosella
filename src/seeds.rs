use rand::{SeedableRng, rngs::StdRng};

pub fn sample_positions(n: usize, k: usize, seed: u64) -> Vec<usize> {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut positions = (0..n).collect::<Vec<_>>();
    let k = k.min(n);
    for at in 0..k {
        crate::rows::draw(&mut rng, &mut positions, at);
    }
    positions.truncate(k);
    positions
}
