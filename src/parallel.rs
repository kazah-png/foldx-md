//! Deterministic data parallelism on scoped OS threads (no external crates).
//!
//! Work is split into a **fixed** number of chunks, independent of how many cores the machine
//! has. Every chunk produces its own partial result, and partial results are always combined in
//! chunk order. Floating-point results are therefore bit-identical on any machine and with any
//! thread count, including a single thread, which preserves the reproducibility of seeded
//! trajectories.
//!
//! Whether a kernel runs in parallel is decided from the amount of work alone (never from the
//! hardware), for the same reason.

use std::cell::Cell;
use std::sync::OnceLock;

thread_local! {
    static IN_WORKER: Cell<bool> = const { Cell::new(false) };
}

/// True on threads that are themselves parallel workers (chunk workers or replica threads).
pub fn in_worker() -> bool {
    IN_WORKER.with(Cell::get)
}

/// Run `f` with the current thread marked as a parallel worker.
///
/// Kernels called inside `f` evaluate their chunks serially rather than spawning nested threads,
/// which avoids oversubscription (for example 8 replica threads × 12 kernel threads). The chunk
/// decomposition is unchanged, so results stay bit-identical.
pub fn as_worker<R>(f: impl FnOnce() -> R) -> R {
    let prev = IN_WORKER.with(|w| w.replace(true));
    let out = f();
    IN_WORKER.with(|w| w.set(prev));
    out
}

/// Number of chunks every parallel kernel is split into.
pub const CHUNKS: usize = 16;

/// Minimum number of pair interactions before a kernel goes parallel; below this, thread
/// start-up costs more than it saves (and small peptides are already parallelised across
/// replica-exchange replicas).
pub const PAIR_THRESHOLD: usize = 120_000;

/// Worker threads used for chunked kernels: the `FOLDX_THREADS` environment variable if set,
/// otherwise the available hardware parallelism (capped at [`CHUNKS`]).
pub fn threads() -> usize {
    static T: OnceLock<usize> = OnceLock::new();
    *T.get_or_init(|| {
        std::env::var("FOLDX_THREADS")
            .ok()
            .and_then(|s| s.parse::<usize>().ok())
            .filter(|&t| t > 0)
            .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()))
            .min(CHUNKS)
    })
}

/// Evaluate `f(chunk)` for `chunk in 0..n_chunks` and return the results in chunk order.
/// Chunks are distributed round-robin over [`threads`] scoped threads.
pub fn map_chunks<T, F>(n_chunks: usize, f: F) -> Vec<T>
where
    T: Send,
    F: Fn(usize) -> T + Sync,
{
    let nt = threads().min(n_chunks).max(1);
    if nt == 1 || in_worker() {
        return (0..n_chunks).map(&f).collect();
    }
    let mut slots: Vec<Option<T>> = (0..n_chunks).map(|_| None).collect();
    std::thread::scope(|s| {
        let handles: Vec<_> = (0..nt)
            .map(|w| {
                let f = &f;
                s.spawn(move || {
                    as_worker(|| {
                        (w..n_chunks)
                            .step_by(nt)
                            .map(|k| (k, f(k)))
                            .collect::<Vec<_>>()
                    })
                })
            })
            .collect();
        for h in handles {
            for (k, v) in h.join().expect("worker thread panicked") {
                slots[k] = Some(v);
            }
        }
    });
    slots
        .into_iter()
        .map(|s| s.expect("chunk result"))
        .collect()
}

/// Split `0..len` into `n` contiguous ranges of near-equal length.
pub fn even_ranges(len: usize, n: usize) -> Vec<std::ops::Range<usize>> {
    (0..n).map(|k| (k * len / n)..((k + 1) * len / n)).collect()
}

/// Split the rows `0..n` of the upper triangle {(i, j) : i < j < n} into `parts` contiguous row
/// ranges with near-equal numbers of pairs (row i holds n − 1 − i pairs).
pub fn triangle_ranges(n: usize, parts: usize) -> Vec<std::ops::Range<usize>> {
    let total = n * n.saturating_sub(1) / 2;
    let mut out = Vec::with_capacity(parts);
    let mut start = 0usize;
    let mut acc = 0usize;
    for k in 1..=parts {
        let target = total * k / parts;
        let mut end = start;
        while end < n && acc < target {
            acc += n - 1 - end;
            end += 1;
        }
        if k == parts {
            end = n;
        }
        out.push(start..end);
        start = end;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn map_chunks_preserves_order() {
        let v = map_chunks(CHUNKS, |k| k * k);
        assert_eq!(v, (0..CHUNKS).map(|k| k * k).collect::<Vec<_>>());
    }

    #[test]
    fn nested_map_chunks_runs_serially_with_identical_results() {
        let outer = map_chunks(4, |a| {
            assert!(threads() == 1 || in_worker());
            map_chunks(CHUNKS, move |k| (a * 100 + k) as f64 * 0.1)
                .iter()
                .sum::<f64>()
        });
        let serial: Vec<f64> = (0..4)
            .map(|a| (0..CHUNKS).map(|k| (a * 100 + k) as f64 * 0.1).sum::<f64>())
            .collect();
        assert_eq!(outer, serial);
        assert!(!in_worker());
        assert!(as_worker(in_worker));
        assert!(!in_worker());
    }

    #[test]
    fn triangle_ranges_cover_and_balance() {
        for n in [0usize, 1, 2, 17, 1000] {
            let r = triangle_ranges(n, CHUNKS);
            assert_eq!(r.len(), CHUNKS);
            assert_eq!(r.first().unwrap().start, 0);
            assert_eq!(r.last().unwrap().end, n);
            for w in r.windows(2) {
                assert_eq!(w[0].end, w[1].start);
            }
            if n == 1000 {
                let pairs =
                    |rg: &std::ops::Range<usize>| rg.clone().map(|i| n - 1 - i).sum::<usize>();
                let ideal = n * (n - 1) / 2 / CHUNKS;
                for rg in &r {
                    assert!(pairs(rg).abs_diff(ideal) < n, "unbalanced chunk {rg:?}");
                }
            }
        }
    }
}
