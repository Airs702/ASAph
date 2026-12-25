// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! Switches read from the environment, for tests and measurements: two routes
//! to the same answer can be compared without building twice. README.md lists
//! them.
//!
//! Not every shortcut has one. benchmarks/why/variants.py makes a copy of the
//! engine in which some of the others can be switched off when it is compiled.
//! What a new one needs: docs/adr/0012.

use std::cell::Cell;

/// What the variable asks for: `Some(true)`, `Some(false)`, or `None` when it
/// is not set or says something else, so that a typing error keeps the default.
pub(crate) fn forced(name: &str) -> Option<bool> {
    parse(std::env::var(name).ok().as_deref())
}

/// The part of `forced` that can be tested without touching the environment
/// other threads read.
fn parse(value: Option<&str>) -> Option<bool> {
    match value?.trim().to_ascii_lowercase().as_str() {
        "1" | "true" | "yes" | "on" => Some(true),
        "0" | "false" | "no" | "off" | "" => Some(false),
        _ => None,
    }
}

/// A whole number, when the variable holds one.
pub(crate) fn number(name: &str) -> Option<usize> {
    std::env::var(name).ok()?.trim().parse().ok()
}

/// `ASAPH_STATS`: say on stderr which route was taken and how much it did. Any
/// value turns it on, 0 too.
pub(crate) fn stats() -> bool {
    std::env::var_os("ASAPH_STATS").is_some()
}

/// What a batch asks of the threads that work on one item (docs/adr/0022).
#[derive(Clone, Copy)]
pub(crate) struct Threads {
    /// How many threads read the lengths, sort the edges and look at the
    /// groups of equal length.
    pub prep: usize,
    /// How many threads read a file of lengths.
    pub read: usize,
}

thread_local! {
    /// What the batch that runs on this thread asks for. A batch sets it
    /// where it starts an item and nowhere else: every number is read on the
    /// thread of the item and passed down from there.
    static ASKED: Cell<Option<Threads>> = const { Cell::new(None) };
}

/// What a batch asks for on this thread, for as long as it lives. It puts
/// back what was asked before, and it is dropped on the thread that made it.
pub(crate) struct Asked(Option<Threads>);

impl Drop for Asked {
    fn drop(&mut self) {
        ASKED.with(|asked| asked.set(self.0));
    }
}

/// `threads` on this thread, for as long as the returned value lives.
pub(crate) fn ask(threads: Threads) -> Asked {
    Asked(ASKED.with(|asked| asked.replace(Some(threads))))
}

fn asked() -> Option<Threads> {
    ASKED.with(Cell::get)
}

/// How many threads may share the work on this many lengths or edges before
/// the pass over the edges: one below `PARALLEL_FROM` of them, else as many as
/// `RAYON_NUM_THREADS` asks for, if that is more than one and the pool of the
/// process has them. The pass itself stays on one thread. In a batch, what the
/// batch asks for.
pub(crate) fn prep_threads(items: usize) -> usize {
    if let Some(threads) = asked() {
        return threads.prep;
    }
    // The size of the pool comes last: asking for it starts the threads.
    #[cfg(feature = "parallel")]
    if items >= crate::utils::PARALLEL_FROM {
        if let Some(wanted) = number("RAYON_NUM_THREADS").filter(|&n| n > 1) {
            return wanted.min(rayon::current_num_threads());
        }
    }
    #[cfg(not(feature = "parallel"))]
    let _ = items;
    1
}

/// The most threads that read a file of lengths (docs/adr/0018).
const READ_THREADS_MAX: usize = 8;

/// How many threads may read a file of `lengths` lengths: what `prep_threads`
/// gives, at most `READ_THREADS_MAX` (docs/adr/0018). In a batch, what the
/// batch asks for.
pub fn read_threads(lengths: usize) -> usize {
    match asked() {
        Some(threads) => threads.read,
        None => prep_threads(lengths),
    }
    .min(READ_THREADS_MAX)
}

#[cfg(test)]
mod tests {
    use super::{ask, parse, prep_threads, read_threads, Threads};

    #[test]
    fn switches_say_on_off_or_nothing() {
        for on in ["1", "true", "True", "yes", "ON", " yes "] {
            assert_eq!(parse(Some(on)), Some(true), "{on:?}");
        }
        for off in ["0", "false", "False", "no", "Off", " 0 ", ""] {
            assert_eq!(parse(Some(off)), Some(false), "{off:?}");
        }
        for neither in ["maybe", "2", "-1"] {
            assert_eq!(parse(Some(neither)), None, "{neither:?}");
        }
        assert_eq!(parse(None), None);
    }

    /// What a batch asks for holds on the thread of its item and nowhere
    /// else, and only for as long as the item runs.
    #[test]
    fn a_batch_asks_on_the_thread_of_its_item() {
        let before = (prep_threads(1 << 22), read_threads(1 << 22));
        {
            let _asked = ask(Threads { prep: 3, read: 2 });
            assert_eq!((prep_threads(1 << 22), read_threads(1 << 22)), (3, 2));
        }
        assert_eq!((prep_threads(1 << 22), read_threads(1 << 22)), before);
    }
}
