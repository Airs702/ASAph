// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! Numbering of simplices, arithmetic modulo a prime, disjoint sets.

pub mod binomial;
pub mod field;
pub mod union_find;

pub use binomial::{edge_ends, BinomialCoeffTable};
pub use union_find::UnionFind;

/// Below this many lengths the threads of the preparation do not pay: on the
/// matrix suite 1200 points (719,400 lengths) ran a third slower on eight
/// threads, and 3000 points (4.5 million lengths) and more ran as fast or
/// faster.
pub(crate) const PARALLEL_FROM: usize = 1 << 22;

/// Asks for huge pages behind `block`, where the system has them. A walk
/// over hundreds of megabytes in steps of a few bytes leaves the TLB on every
/// step when the pages are 4 KiB; the scatter of the edges and the rows of
/// bits of the pass are such walks. Nothing changes but which pages back the
/// block, and nothing happens where the call does not exist.
#[cfg(target_os = "linux")]
pub(crate) fn huge_pages<T>(block: &mut [T]) {
    unsafe extern "C" {
        fn madvise(addr: *mut std::ffi::c_void, len: usize, advice: i32) -> i32;
        fn sysconf(name: i32) -> i64;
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
pub(crate) fn huge_pages<T>(_: &mut [T]) {}

/// What `work` gives for every block of `size` elements of `items`, combined
/// over the blocks. On `threads` threads of a pool of its own when there are
/// more than one, on the calling thread otherwise.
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
    // The pool of the process, which `RAYON_NUM_THREADS` sizes: a pool of its
    // own would cost more than it saves for a scan.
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
