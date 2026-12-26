//! Several matrices at once. What can be done on many threads is done first,
//! for every item: `prepare` runs on a pool of all the cores, where the
//! threads that read the lengths, sort the edges and look at the groups of
//! equal length are shared between the items. Then `run` is given every item
//! that was prepared, each on a thread of its own and on no other thread
//! (docs/adr/0022). Where the system starts no thread for a worker, or a
//! worker cannot get a pool of one thread, the calling thread takes the items.

use crate::switches::{ask, Threads};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::Mutex;

/// How a batch is run.
#[derive(Clone, Copy, Debug, Default)]
pub struct Batch {
    /// How many items are computed at the same time. Zero asks for as many as
    /// there are cores, and never more than there are items.
    pub workers: usize,
}

/// What `run` gives for every item, in the order of the items. Where
/// `prepare` or `run` was refused, or ended in a panic, the item has that as
/// its error and the others are computed all the same.
pub fn batch<T, P, R>(
    items: Vec<T>,
    plan: Batch,
    prepare: impl Fn(T) -> Result<P, String> + Send + Sync,
    run: impl Fn(P) -> Result<R, String> + Send + Sync,
) -> Vec<Result<R, String>>
where
    T: Send,
    P: Send,
    R: Send,
{
    let count = items.len();
    if count == 0 {
        return Vec::new();
    }
    let cores = std::thread::available_parallelism().map_or(1, usize::from);
    let workers = if plan.workers == 0 {
        count.min(cores)
    } else {
        plan.workers.min(count)
    };
    let prepared = prepare_all(items, cores, &prepare);
    run_all(prepared, workers, &run)
}

/// What `prepare` gives for every item, in the order of the items.
fn prepare_all<T, P>(
    items: Vec<T>,
    cores: usize,
    prepare: &(impl Fn(T) -> Result<P, String> + Send + Sync),
) -> Vec<Option<Result<P, String>>>
where
    T: Send,
    P: Send,
{
    let one = |item: T, threads: Threads| {
        let _asked = ask(threads);
        Some(guarded(|| prepare(item)))
    };
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        // A file is read on as many threads as there are cores for every item
        // prepared at the same time. The pool shares its threads between the
        // items, and an item may split its work into as many pieces as it has
        // cores: the threads that are free take them.
        let read = (cores / items.len().min(cores)).max(1);
        let shared = Threads { prep: cores, read };
        match rayon::ThreadPoolBuilder::new().num_threads(cores).build() {
            Ok(pool) => pool.install(|| {
                items
                    .into_par_iter()
                    .map(|item| one(item, shared))
                    .collect()
            }),
            // Without a pool an item has the thread it runs on, and no other.
            Err(_) => items
                .into_iter()
                .map(|item| one(item, Threads { prep: 1, read: 1 }))
                .collect(),
        }
    }
    #[cfg(not(feature = "parallel"))]
    {
        let _ = cores;
        items
            .into_iter()
            .map(|item| one(item, Threads { prep: 1, read: 1 }))
            .collect()
    }
}

/// What `run` gives for every item, in the order of the items. A worker takes
/// the next item until there is none left; the calling thread takes what the
/// workers left.
fn run_all<P, R>(
    prepared: Vec<Option<Result<P, String>>>,
    workers: usize,
    run: &(impl Fn(P) -> Result<R, String> + Send + Sync),
) -> Vec<Result<R, String>>
where
    P: Send,
    R: Send,
{
    let count = prepared.len();
    let queue = Mutex::new(prepared.into_iter().enumerate());
    let slots: Vec<Mutex<Option<Result<R, String>>>> =
        (0..count).map(|_| Mutex::new(None)).collect();
    let work = || {
        // one thread for the item, and nothing of the preparation is left
        let _asked = ask(Threads { prep: 1, read: 1 });
        loop {
            // the lock is held for the taking of an item, not for its run
            let next = queue.lock().unwrap_or_else(|e| e.into_inner()).next();
            let Some((index, item)) = next else { break };
            let outcome = match item {
                Some(Ok(prepared)) => guarded(|| run(prepared)),
                Some(Err(refused)) => Err(refused),
                None => Err("the item was not prepared".to_string()),
            };
            *slots[index].lock().unwrap_or_else(|e| e.into_inner()) = Some(outcome);
        }
    };
    #[cfg(feature = "parallel")]
    {
        // a pool of one thread: what the item asks of the threads of the
        // process, and the pool of the process itself, are not its
        let worker = || {
            // Where the pool cannot be built, the worker takes no item: what
            // the item does on many threads would wait for the threads of a
            // pool that it is not in, and a forked child has none. The calling
            // thread computes what is left.
            if let Ok(pool) = rayon::ThreadPoolBuilder::new().num_threads(1).build() {
                pool.install(work);
            }
        };
        std::thread::scope(|scope| {
            for _ in 0..workers {
                // A worker that the system does not start is not a reason to
                // panic: the ones that are started take the whole queue, and
                // the calling thread takes what they left.
                let _ = std::thread::Builder::new().spawn_scoped(scope, worker);
            }
        });
        work();
    }
    #[cfg(not(feature = "parallel"))]
    {
        let _ = workers;
        work();
    }
    slots
        .into_iter()
        .map(|slot| {
            slot.into_inner()
                .unwrap_or_else(|e| e.into_inner())
                .unwrap_or_else(|| Err("the item was not computed".to_string()))
        })
        .collect()
}

/// What `job` gives, or the message of the panic it ended in.
fn guarded<T>(job: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
    match catch_unwind(AssertUnwindSafe(job)) {
        Ok(result) => result,
        Err(panic) => Err(panic_message(panic)),
    }
}

fn panic_message(panic: Box<dyn std::any::Any + Send>) -> String {
    let said = panic
        .downcast_ref::<&str>()
        .map(|said| said.to_string())
        .or_else(|| panic.downcast_ref::<String>().cloned());
    match said {
        Some(said) => format!("panicked: {said}"),
        None => "panicked".to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::{batch, Batch};
    use crate::matrix::DenseDistanceMatrix;
    use crate::{prepare_dense, rips_dense, run_prepared, Options, RipsResults};

    /// Five points on a line, `step` apart.
    fn line(step: f32) -> DenseDistanceMatrix {
        let lengths: Vec<f32> = (1..5)
            .flat_map(|u| (0..u).map(move |v| (u - v) as f32 * step))
            .collect();
        DenseDistanceMatrix::from_lower_triangle(lengths).unwrap()
    }

    fn same(a: &Result<RipsResults, String>, b: &Result<RipsResults, String>) -> bool {
        match (a, b) {
            (Ok(a), Ok(b)) => {
                a.births_and_deaths_by_dim == b.births_and_deaths_by_dim
                    && a.flat_cocycles_by_dim == b.flat_cocycles_by_dim
                    && a.num_edges == b.num_edges
            }
            (Err(a), Err(b)) => a == b,
            _ => false,
        }
    }

    fn nothing(edges: usize) -> RipsResults {
        RipsResults {
            births_and_deaths_by_dim: Vec::new(),
            flat_cocycles_by_dim: Vec::new(),
            num_edges: edges,
        }
    }

    fn options() -> Options {
        Options {
            max_dim: 2,
            cocycles: true,
            ..Options::default()
        }
    }

    #[test]
    fn a_batch_gives_what_the_calls_one_after_another_give() {
        let items = vec![line(1.0), line(0.5), line(2.0), line(1.5)];
        let want: Vec<_> = items
            .iter()
            .cloned()
            .map(|m| rips_dense(m, options()))
            .collect();
        for workers in [0, 1, 2, 4] {
            let got = batch(
                items.clone(),
                Batch { workers },
                |m| prepare_dense(m, options()),
                |p| Ok(run_prepared(p)),
            );
            assert_eq!(got.len(), want.len());
            assert!(
                got.iter().zip(&want).all(|(a, b)| same(a, b)),
                "workers {workers}"
            );
        }
    }

    #[test]
    fn an_item_that_fails_does_not_stop_the_others() {
        let got = batch(
            vec![1u32, 2, 3, 4],
            Batch { workers: 2 },
            |n| {
                if n == 2 {
                    Err("refused".to_string())
                } else {
                    Ok(n)
                }
            },
            |n| {
                if n == 3 {
                    panic!("no");
                }
                Ok(nothing(n as usize))
            },
        );
        assert_eq!(got[0].as_ref().map(|r| r.num_edges), Ok(1));
        assert_eq!(got[1].as_ref().unwrap_err(), "refused");
        assert!(got[2].as_ref().unwrap_err().starts_with("panicked: no"));
        assert_eq!(got[3].as_ref().map(|r| r.num_edges), Ok(4));
    }

    #[test]
    fn nothing_in_gives_nothing_out() {
        let got = batch(Vec::<u32>::new(), Batch::default(), Ok, |n| {
            Ok(nothing(n as usize))
        });
        assert!(got.is_empty());
    }
}
