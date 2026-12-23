//! Sums over rows that are the same for any number of threads (a floating-point sum depends on its order): fixed blocks,
//! joined pairwise along a fixed tree.

/// Rows 0..n folded in blocks of `size`, `join`ed in halves.
pub fn fold_blocks<A: Send>(n: usize, size: usize, init: &(impl Fn() -> A + Sync), f: &(impl Fn(&mut A, usize) + Sync), join: &(impl Fn(&mut A, &A) + Sync)) -> A {
    fn go<A: Send>(b: std::ops::Range<usize>, block: &(impl Fn(usize) -> A + Sync), join: &(impl Fn(&mut A, &A) + Sync)) -> A {
        if b.len() <= 1 {
            return block(b.start);
        }
        let mid = b.start + b.len() / 2;
        let (mut x, y) = he_par::join(|| go(b.start..mid, block, join), || go(mid..b.end, block, join));
        join(&mut x, &y);
        x
    }
    let block = |b: usize| {
        let mut a = init();
        for i in b * size..((b + 1) * size).min(n) {
            f(&mut a, i);
        }
        a
    };
    go(0..n.div_ceil(size), &block, join)
}

/// The block size for accumulators of the size of the gene list: at most 128 blocks, of `min` rows or more.
pub fn block(n: usize, min: usize) -> usize {
    n.div_ceil(128).max(min)
}

/// a += b
pub fn add<T: Copy + std::ops::AddAssign>(a: &mut [T], b: &[T]) {
    a.iter_mut().zip(b).for_each(|(x, y)| *x += *y);
}
