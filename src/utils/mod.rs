// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! Numbering of simplices, arithmetic modulo a prime, disjoint sets.

pub mod binomial;
pub mod field;
pub mod union_find;

pub use binomial::{edge_ends, BinomialCoeffTable};
pub use union_find::UnionFind;

/// From this many lengths on, reading the lengths and sorting the edges may
/// use more than one thread; below it they stay on one (docs/adr/0013).
#[cfg(feature = "parallel")]
pub(crate) const PARALLEL_FROM: usize = 1 << 22;

/// Asks for huge pages behind `block`, where the system has them
/// (docs/adr/0014). Nothing changes but which pages back the block, and
/// nothing happens where the call does not exist.
#[cfg(target_os = "linux")]
pub fn huge_pages<T>(block: &mut [T]) {
    unsafe extern "C" {
        fn madvise(addr: *mut std::ffi::c_void, len: usize, advice: i32) -> i32;
        fn sysconf(name: i32) -> std::ffi::c_long;
    }
    // the advice of `madvise` and the name of the page size on Linux
    const MADV_HUGEPAGE: i32 = 14;
    const SC_PAGESIZE: i32 = 30;
    let size = std::mem::size_of_val(block);
    // SAFETY: both calls only read what the system says.
    let page = unsafe { sysconf(SC_PAGESIZE) } as usize;
    if size < 2 << 20 || page == 0 {
        return;
    }
    // The advice wants an address of a page, and the allocator keeps a few
    // bytes in front of a block: take the pages around the block.
    let end = block.as_mut_ptr() as usize + size;
    let from = block.as_mut_ptr() as usize & !(page - 1);
    // SAFETY: the pages are the mapping of the block and what the allocator
    // keeps in front of it; the call only gives advice about them.
    unsafe { madvise(from as *mut std::ffi::c_void, end - from, MADV_HUGEPAGE) };
}

/// Where the call does not exist there is nothing to ask for.
#[cfg(not(target_os = "linux"))]
pub fn huge_pages<T>(_: &mut [T]) {}

/// What `work` gives for every block of `size` elements of `items`, combined
/// over the blocks. On `threads` threads of the pool of the process when
/// there are more than one, on the calling thread otherwise.
pub(crate) fn over_blocks<T, W, C>(
    items: &[f32],
    size: usize,
    threads: usize,
    identity: T,
    work: W,
    combine: C,
) -> T
where
    T: Send + Sync + Copy,
    W: Fn(&[f32]) -> T + Send + Sync,
    C: Fn(T, T) -> T + Send + Sync,
{
    // the pool of the process, which `RAYON_NUM_THREADS` sizes (docs/adr/0013)
    #[cfg(feature = "parallel")]
    if threads > 1 {
        use rayon::prelude::*;
        return items
            .par_chunks(size)
            .map(work)
            .reduce(|| identity, combine);
    }
    #[cfg(not(feature = "parallel"))]
    let _ = threads;
    items.chunks(size).map(work).fold(identity, combine)
}
