//! Streaming k-way merges of FastK tables (the union of their k-mers in
//! order), split into ranges of k-mer space that threads merge separately.
//! Used by `enrich` and `shared`.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::fastk::ktab::Stream;
use crate::fastk::FastkTable;
use crate::kmer::Code;

/// Entry bounds of ranges of k-mer space, one `Vec` (an entry index per
/// table) per boundary: range `r` is `b[r][i]..b[r+1][i]` in table `i`.
/// Cut at quantiles of the largest table, about 256K of its entries per
/// range and at least one range per thread.
/// The k-mers are decoded as `C` codes.
pub(crate) fn chunk_bounds<C: Code>(fx: &[&FastkTable]) -> Vec<Vec<u64>> {
    let n = fx.len();
    let pivot = (0..n).fold(0, |p, a| if fx[a].len() > fx[p].len() { a } else { p });
    let plen = fx[pivot].len();
    let chunks = ((plen >> 18) as usize).max(rayon::current_num_threads()).max(1);
    let mut bounds: Vec<Vec<u64>> = vec![vec![0; n]];
    for c in 1..chunks {
        let p = plen * c as u64 / chunks as u64;
        if p == 0 || p >= plen {
            continue;
        }
        let x = fx[pivot].entry::<C>(p).0;
        bounds.push(fx.iter().map(|t| t.lower_bound(x)).collect());
    }
    bounds.push(fx.iter().map(|t| t.len()).collect());
    bounds.dedup();
    bounds
}

/// Merges entries `from[i]..to[i]` of the tables, calling
/// `f(kmer, counts, hit)` once per distinct k-mer, in order, with its count
/// in every table (0 if absent) and the tables that hold it (ascending).
pub(crate) fn merge_union<C: Code>(tabs: &[&FastkTable], from: &[u64], to: &[u64], mut f: impl FnMut(C, &[u16], &[usize])) {
    let n = tabs.len();
    // decode buffers of all tables together stay around 1-2 MB
    let block = ((1u64 << 20) / n as u64).clamp(1 << 10, 1 << 14);
    let mut cur: Vec<Stream<C>> = (0..n).map(|i| Stream::with_block(tabs[i], from[i], to[i], block)).collect();
    let mut counts = vec![0u16; n];
    let mut hit = Vec::with_capacity(n);
    if n <= 4 {
        loop {
            let mut best = None;
            for c in &cur {
                if c.live() {
                    let x = c.head().0;
                    if best.is_none_or(|b| x < b) {
                        best = Some(x);
                    }
                }
            }
            let Some(x) = best else { return };
            hit.clear();
            for (i, c) in cur.iter_mut().enumerate() {
                if c.live() && c.head().0 == x {
                    counts[i] = c.head().1;
                    hit.push(i);
                    c.advance();
                }
            }
            f(x, &counts, &hit);
            for &i in &hit {
                counts[i] = 0;
            }
        }
    }
    let mut heap: BinaryHeap<Reverse<(C, usize)>> =
        cur.iter().enumerate().filter(|(_, c)| c.live()).map(|(i, c)| Reverse((c.head().0, i))).collect();
    while let Some(Reverse((x, i))) = heap.pop() {
        hit.clear();
        hit.push(i);
        while let Some(&Reverse((y, j))) = heap.peek() {
            if y != x {
                break;
            }
            heap.pop();
            hit.push(j);
        }
        // the heap pops equal k-mers by table index: hit is ascending
        for &j in &hit {
            let c = &mut cur[j];
            counts[j] = c.head().1;
            c.advance();
            if c.live() {
                heap.push(Reverse((c.head().0, j)));
            }
        }
        f(x, &counts, &hit);
        for &j in &hit {
            counts[j] = 0;
        }
    }
}
