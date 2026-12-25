// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! Switches read from the environment, for tests and measurements: two routes
//! to the same answer can be compared without building twice. README.md lists
//! them.
//!
//! Not every shortcut has one. benchmarks/why/variants.py makes a copy of the
//! engine in which some of the others can be switched off when it is compiled.
//! What a new one needs: docs/adr/0012.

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

/// How many threads may share the work on this many lengths or edges before the
/// pass over the edges: one below `PARALLEL_FROM` of them, else as many as
/// `RAYON_NUM_THREADS` asks for, if that is more than one and the pool of the
/// process has them. The pass itself stays on one thread.
pub(crate) fn prep_threads(items: usize) -> usize {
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
/// gives, at most `READ_THREADS_MAX` (docs/adr/0018).
pub fn read_threads(lengths: usize) -> usize {
    prep_threads(lengths).min(READ_THREADS_MAX)
}

#[cfg(test)]
mod tests {
    use super::parse;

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
}
