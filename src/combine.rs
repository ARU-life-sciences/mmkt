//! Set operations on k-mer tables, as FastK's Logex (`mmkt combine`).
//!
//! An [`Assignment`] `NAME = EXPR` names an output and gives an expression
//! over up to 10 input tables, written `A` to `J` (either case) in the order
//! the tables are given. [`combine`] evaluates every assignment in one
//! merge of the tables and writes each result as a table (`NAME.ktab` and
//! its parts) and/or a histogram (`NAME.hist`), identical to Logex's.
//!
//! | Expression | Keeps a k-mer that is | With count |
//! |---|---|---|
//! | `A` | in table A | A's |
//! | `X &m Y` | in both | `m` of the two counts |
//! | `X \|m Y` | in either | `m` of the two if in both, else the one there is |
//! | `X ^ Y` | in exactly one | that one's |
//! | `X - Y` | in X and not in Y | X's |
//! | `X[ranges]` | in X with a count in one of the ranges | X's |
//! | `X{ranges}` | in X, with a GC percent (rounded down) in one of the ranges | X's |
//! | `#X` | as X | 1 |
//! | `(X)` | grouping | |
//!
//! - The modulator `m` after `&` or `|` says how two counts combine: `+`
//!   sum, `-` left minus right (a k-mer left at 0 or less is dropped), `<`
//!   the smaller, `>` the larger, `*` the mean rounded down, `.` the left
//!   one. A bare `&` or `|` is only allowed inside `#`, where counts do not
//!   matter (`#(A & B)`).
//! - Ranges are comma-separated: `N`, `N-M`, `N-` (N and up) or `-M` (1 to
//!   M), as in `A[2-10,50-]`. Filters apply to a letter, a `#` term or a
//!   parenthesised expression; no space between consecutive filters.
//! - `&` binds tightest, then `^`, then `-`, then `|`; each is
//!   left-associative. Spaces between terms are allowed.
//! - Counts written to a table are clipped at 32767.
//!
//! Example: compare the k-mers of reads with those of an assembly.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-combinemod", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::combine::{combine, Assignment, CombineOptions, Expr};
//! use mmkt::{Counter, Histogram, Table, TableOptions};
//!
//! // reads: acgta 6, cgtac 6, aaaaa 4; assembly: acgta 3, cgtac 3, ccccc 2
//! let reads = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "ACGTACGTAC", "TTTTTTTT"])?;
//! let asm = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "GGGGGG"])?;
//! reads.write_table(dir.join("reads"), &TableOptions::default())?;
//! asm.write_table(dir.join("asm"), &TableOptions::default())?;
//! let tables = [Table::open(dir.join("reads"))?, Table::open(dir.join("asm"))?]; // A, B
//!
//! let jobs = [
//!     // solid read k-mers (count 3 or more) the assembly lacks
//!     Assignment::new(dir.join("missing"), Expr::parse("A[3-] - B", 2)?),
//!     // assembly k-mers in no read: likely errors
//!     Assignment::new(dir.join("errors"), Expr::parse("B - A", 2)?),
//! ];
//! let opts = CombineOptions { histogram: Some(1..=100), table: true, threads: 2 };
//! let hists = combine(&jobs, &tables, &opts)?; // missing.ktab/.hist, errors.ktab/.hist
//!
//! let missing = Table::open(dir.join("missing"))?;
//! let listed: Vec<String> = missing.iter().map(|(x, n)| format!("{x} {n}")).collect();
//! assert_eq!(listed, ["aaaaa 4"]);
//! assert_eq!(missing.min_count(), 3); // the smallest count the expression can give
//!
//! let errors = hists[1].as_ref().unwrap();
//! assert_eq!((errors.distinct(), errors.get(2)), (1, 1)); // ccccc, count 2
//! assert_eq!(&Histogram::open(dir.join("errors"))?, errors);
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! [`Expr`] can also be used on its own, to evaluate an expression on the
//! counts of a k-mer.

use std::fs::File;
use std::ops::RangeInclusive;
use std::os::unix::fs::FileExt;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Condvar, Mutex};

use rayon::prelude::*;

use crate::error::IoContext;
use crate::fastk::ktab::{kmer_bytes, Stream, PART_HEADER};
use crate::fastk::{begin_output, check_not_input, check_output_dir, fastk_path, ktab_paths, remove_stale_parts, write_atomic, FastkTable};
use crate::hist::Histogram;
use crate::kmer::{with_code, Code};
use crate::{Error, Result, Table};

/// Most tables one Logex run takes.
pub const MAX_TABLES: usize = 10;

/// How `&` and `|` combine the counts of a k-mer present on both sides.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Modulator {
    /// `*`: (left + right) / 2, rounded down
    Average,
    /// `+`: left + right
    Sum,
    /// `-`: left - right, at least 0
    Subtract,
    /// `<`: the smaller
    Min,
    /// `>`: the larger
    Max,
    /// `.`: left if non-zero, else right
    Left,
    /// none (only inside `#`): 1
    One,
}

#[derive(Clone, Debug)]
enum Node {
    Or(Modulator, Box<Node>, Box<Node>),
    And(Modulator, Box<Node>, Box<Node>),
    Minus(Box<Node>, Box<Node>),
    Xor(Box<Node>, Box<Node>),
    /// count filter: sorted, merged inclusive ranges
    Count(Box<Node>, Vec<(i64, i64)>),
    /// GC-percent filter
    Gc(Box<Node>, Vec<(i64, i64)>),
    /// `#`: with no filter inside, the subexpression's logic table
    Num(Box<Node>, Option<Vec<bool>>),
    Arg(usize),
    /// a fixed count (only in trees [`fold`]ed for one presence mask)
    Const(i64),
}

/// The count of a k-mer under an expression, for one presence mask: the
/// expression [`fold`]ed, then in one of the common forms if it has one.
#[derive(Clone, Debug)]
enum Fast {
    Const(i64),
    /// a table's count, filtered or not
    Leaf(Leaf),
    /// `a &m b`
    And(Modulator, Leaf, Leaf),
    /// `a |m b`
    Or(Modulator, Leaf, Leaf),
    Tree(Node),
}

/// An operand of a [`Fast`] form: table i's count, or `i[ranges]`.
#[derive(Clone, Debug)]
enum Leaf {
    Arg(usize),
    Count(usize, Vec<(i64, i64)>),
}

impl Leaf {
    fn new(t: Node) -> std::result::Result<Leaf, Node> {
        match t {
            Node::Arg(i) => Ok(Leaf::Arg(i)),
            Node::Count(a, r) => match *a {
                Node::Arg(i) => Ok(Leaf::Count(i, r)),
                a => Err(Node::Count(Box::new(a), r)),
            },
            t => Err(t),
        }
    }

    #[inline]
    fn eval(&self, cnt: &[i64]) -> i64 {
        match self {
            Leaf::Arg(i) => cnt[*i],
            Leaf::Count(i, r) => count_filter(cnt[*i], r),
        }
    }

    fn node(self) -> Node {
        match self {
            Leaf::Arg(i) => Node::Arg(i),
            Leaf::Count(i, r) => Node::Count(Box::new(Node::Arg(i)), r),
        }
    }
}

impl Fast {
    fn new(t: Node) -> Fast {
        // both operands leaves, else the operands back as they were
        fn pair(a: Node, b: Node) -> std::result::Result<(Leaf, Leaf), (Node, Node)> {
            match (Leaf::new(a), Leaf::new(b)) {
                (Ok(a), Ok(b)) => Ok((a, b)),
                (a, b) => Err((a.map_or_else(|n| n, Leaf::node), b.map_or_else(|n| n, Leaf::node))),
            }
        }
        match t {
            Node::Const(c) => Fast::Const(c),
            Node::And(m, a, b) => match pair(*a, *b) {
                Ok((a, b)) => Fast::And(m, a, b),
                Err((a, b)) => Fast::Tree(Node::And(m, Box::new(a), Box::new(b))),
            },
            Node::Or(m, a, b) => match pair(*a, *b) {
                Ok((a, b)) => Fast::Or(m, a, b),
                Err((a, b)) => Fast::Tree(Node::Or(m, Box::new(a), Box::new(b))),
            },
            t => match Leaf::new(t) {
                Ok(l) => Fast::Leaf(l),
                Err(t) => Fast::Tree(t),
            },
        }
    }

    /// As [`eval_count`] on the unfolded tree.
    #[inline]
    fn eval(&self, cnt: &[i64], v: usize, gc: i64) -> i64 {
        match self {
            Fast::Const(c) => *c,
            Fast::Leaf(l) => l.eval(cnt),
            Fast::And(m, a, b) => {
                let (x, y) = (a.eval(cnt), b.eval(cnt));
                if x == 0 || y == 0 { 0 } else { modulate(x, y, *m) }
            }
            Fast::Or(m, a, b) => {
                let (x, y) = (a.eval(cnt), b.eval(cnt));
                if x == 0 {
                    y
                } else if y == 0 {
                    x
                } else {
                    modulate(x, y, *m)
                }
            }
            Fast::Tree(t) => eval_count(t, cnt, v, gc),
        }
    }
}

/// `t` for k-mers present in exactly the tables of mask `v`: the counts of
/// the others are 0, and `#` logic tables are fixed, so those parts become
/// constants and fold away, giving the same counts as `t` by
/// [`eval_count`] for every k-mer of mask `v`.
fn fold(t: &Node, v: usize) -> Node {
    use Node::Const;
    let both = |a: &Node, b: &Node| (fold(a, v), fold(b, v));
    match t {
        Node::Arg(i) if v & (1 << i) == 0 => Const(0),
        Node::Arg(i) => Node::Arg(*i),
        Node::Const(c) => Const(*c),
        Node::Num(_, Some(tab)) => Const(tab[v] as i64),
        Node::Num(a, None) => match fold(a, v) {
            Const(c) => Const((c > 0) as i64),
            a => Node::Num(Box::new(a), None),
        },
        Node::Or(m, a, b) => match both(a, b) {
            (Const(0), y) => y,
            (x, Const(0)) => x,
            (Const(x), Const(y)) => Const(modulate(x, y, *m)),
            (x, y) => Node::Or(*m, Box::new(x), Box::new(y)),
        },
        Node::And(m, a, b) => match both(a, b) {
            (Const(0), _) | (_, Const(0)) => Const(0),
            (Const(x), Const(y)) => Const(modulate(x, y, *m)),
            (x, y) => Node::And(*m, Box::new(x), Box::new(y)),
        },
        Node::Minus(a, b) => match both(a, b) {
            (Const(0), _) => Const(0),
            (x, Const(0)) => x,
            (Const(_), Const(_)) => Const(0),
            (x, y) => Node::Minus(Box::new(x), Box::new(y)),
        },
        Node::Xor(a, b) => match both(a, b) {
            (Const(0), y) => y,
            (x, Const(0)) => x,
            (Const(_), Const(_)) => Const(0),
            (x, y) => Node::Xor(Box::new(x), Box::new(y)),
        },
        Node::Count(a, r) => match fold(a, v) {
            Const(c) => Const(count_filter(c, r)),
            a => Node::Count(Box::new(a), r.clone()),
        },
        Node::Gc(a, r) => match fold(a, v) {
            Const(0) => Const(0),
            a => Node::Gc(Box::new(a), r.clone()),
        },
    }
}

/// `x` if it is in one of the ranges `r` (sorted, disjoint), else 0.
#[inline]
fn count_filter(x: i64, r: &[(i64, i64)]) -> i64 {
    for &(lo, hi) in r {
        if x < lo {
            return 0;
        } else if x <= hi {
            return x;
        }
    }
    0
}

/// A parsed expression over tables `A`.. (the grammar is in the
/// [module docs](self)).
///
/// [`Expr::eval`] gives the count an expression gives one k-mer, from its
/// counts in each table:
///
/// ```
/// # fn main() -> mmkt::Result<()> {
/// use mmkt::combine::Expr;
///
/// let sum = Expr::parse("A &+ B", 2)?;
/// assert_eq!(sum.eval(&[3, 4], 0), 7);
/// assert_eq!(sum.eval(&[3, 0], 0), 0); // not in B: not selected
///
/// // A at count 2 or more, else B; the left count where both are there
/// let e = Expr::parse("A[2-] |. B", 2)?;
/// assert_eq!(e.eval(&[1, 5], 0), 5);
/// assert_eq!(e.eval(&[3, 5], 0), 3);
///
/// // in both, counted once; GC percent 40 to 60
/// assert_eq!(Expr::parse("#(A & B)", 2)?.eval(&[3, 4], 0), 1);
/// let gc = Expr::parse("A{40-60}", 1)?;
/// assert_eq!((gc.eval(&[2], 50), gc.eval(&[2], 20)), (2, 0));
///
/// assert_eq!(Expr::parse("A - C", 3)?.tables_used(), 0b101);
///
/// // errors are reported as Logex reports them, with a caret
/// let err = Expr::parse("A & B", 2).unwrap_err().to_string();
/// assert!(err.contains("Modeless operator not in # argument"), "{err}");
/// # Ok(()) }
/// ```
#[derive(Clone, Debug)]
pub struct Expr {
    root: Node,
    /// bit i set: table i is referred to
    uses: u32,
    need_gc: bool,
    /// `logic[v]`: whether a k-mer present in the tables of bitmask `v` can
    /// be selected (count filters are applied later)
    logic: Vec<bool>,
    /// the whole expression is `#(logic)`: every selected k-mer counts 1
    logical: bool,
    /// `fast[v]`: the count for presence mask `v`, where `logic[v]`
    fast: Vec<Fast>,
}

const MESSAGES: [&str; 12] = [
    "Out of memory",
    "Expecting an argument or (",
    "Expecting )",
    "Modeless operator inside argument of [] or {}",
    "Premature end of expression",
    "Expecting a -",
    "Expecting a , or ]",
    "Do not recognize this operator",
    "Largest argument possible is H/h",
    "Modeless operator not in # argument",
    "Invalid modulator",
    "Expecting a , or }",
];

struct Parser<'a> {
    s: &'a [u8],
    at: usize,
    has_filter: bool,
    /// position of a modeless operator in the current #-rooted subtree
    no_mode: Option<usize>,
    need_gc: bool,
    uses: u32,
}

type P<T> = std::result::Result<T, (usize, usize)>; // (message, position)

impl Parser<'_> {
    fn peek(&self) -> u8 {
        self.s.get(self.at).copied().unwrap_or(0)
    }
    fn skip_space(&mut self) {
        while self.peek().is_ascii_whitespace() {
            self.at += 1;
        }
    }
    fn err<T>(&self, msg: usize) -> P<T> {
        Err((msg, self.at))
    }

    fn terminal(&mut self) -> P<Node> {
        self.skip_space();
        let c = self.peek();
        if c == b'(' {
            self.at += 1;
            let v = self.or()?;
            self.skip_space();
            if self.peek() != b')' {
                return self.err(2);
            }
            self.at += 1;
            Ok(v)
        } else if c.is_ascii_alphabetic() {
            let x = (c.to_ascii_lowercase() - b'a') as usize;
            if x > MAX_TABLES {
                return self.err(8);
            }
            self.uses |= 1 << x;
            self.at += 1;
            Ok(Node::Arg(x))
        } else if c == 0 {
            self.err(4)
        } else {
            self.err(1)
        }
    }

    fn num(&mut self) -> P<Node> {
        self.skip_space();
        if self.peek() != b'#' {
            return self.terminal();
        }
        self.at += 1;
        let (hf, hm) = (self.has_filter, self.no_mode);
        self.has_filter = false;
        let v = self.terminal()?;
        if self.has_filter {
            self.has_filter = true;
            self.no_mode = hm;
            Ok(Node::Num(Box::new(v), None))
        } else {
            self.has_filter = hf;
            self.no_mode = hm;
            Ok(Node::Num(Box::new(v), Some(Vec::new())))
        }
    }

    fn number(&mut self) -> i64 {
        let mut x = 0i64;
        while self.peek().is_ascii_digit() {
            x = (10 * x + (self.peek() - b'0') as i64).min(i64::MAX / 20);
            self.at += 1;
        }
        self.skip_space();
        x
    }

    fn filter(&mut self) -> P<Node> {
        let hm = self.no_mode;
        self.no_mode = None;
        let mut v = self.num()?;
        self.skip_space();
        let mut filtered = false;
        while matches!(self.peek(), b'[' | b'{') {
            let gc = self.peek() == b'{';
            let close = if gc { b'}' } else { b']' };
            if gc {
                self.need_gc = true;
            }
            if let Some(p) = self.no_mode {
                return Err((3, p));
            }
            self.has_filter = true;
            self.at += 1;
            self.skip_space();
            // a list of N, N-, -N, N-M (FastK's two passes in one)
            let mut r: Vec<(i64, i64)> = Vec::new();
            loop {
                let c = self.peek();
                if c != b'-' {
                    if c.is_ascii_digit() {
                        let n = self.number();
                        r.push((n, n));
                    }
                    if self.peek() == close {
                        break;
                    }
                    if self.peek() == b',' {
                        self.at += 1;
                        self.skip_space();
                        continue;
                    }
                    if self.peek() != b'-' {
                        return self.err(5);
                    }
                    // a number was read: "N-..."
                } else {
                    r.push((1, 1));
                }
                self.at += 1; // the '-'
                self.skip_space();
                let hi = if self.peek().is_ascii_digit() { self.number() } else { 0x7fff };
                r.last_mut().unwrap().1 = hi;
                if self.peek() == close {
                    break;
                }
                if self.peek() != b',' {
                    return self.err(if close == b']' { 6 } else { 11 });
                }
                self.at += 1;
                self.skip_space();
            }
            self.at += 1; // the close
            r.sort_by_key(|x| x.0);
            let mut m: Vec<(i64, i64)> = Vec::with_capacity(r.len());
            for x in r {
                match m.last_mut() {
                    Some(last) if x.0 <= last.1 => last.1 = last.1.max(x.1),
                    _ => m.push(x),
                }
            }
            v = if gc { Node::Gc(Box::new(v), m) } else { Node::Count(Box::new(v), m) };
            filtered = true;
        }
        // FastK: no space between consecutive filters ("A[2-] [3-]" is an error)
        self.skip_space();
        if filtered || hm.is_some() {
            self.no_mode = hm;
        }
        Ok(v)
    }

    fn modulator(&mut self) -> P<Modulator> {
        let m = match self.peek() {
            b'*' => Modulator::Average,
            b'+' => Modulator::Sum,
            b'-' => Modulator::Subtract,
            b'<' => Modulator::Min,
            b'>' => Modulator::Max,
            b'.' => Modulator::Left,
            c if c == b'(' || c.is_ascii_alphabetic() || c == b'#' || c.is_ascii_whitespace() => {
                self.no_mode = Some(self.at - 1);
                return Ok(Modulator::One);
            }
            _ => return self.err(10),
        };
        self.at += 1;
        Ok(m)
    }

    fn and(&mut self) -> P<Node> {
        let mut v = self.filter()?;
        loop {
            self.skip_space();
            if self.peek() != b'&' {
                return Ok(v);
            }
            self.at += 1;
            let m = self.modulator()?;
            let w = self.filter()?;
            v = Node::And(m, Box::new(v), Box::new(w));
        }
    }

    fn xor(&mut self) -> P<Node> {
        let mut v = self.and()?;
        loop {
            self.skip_space();
            if self.peek() != b'^' {
                return Ok(v);
            }
            self.at += 1;
            let w = self.and()?;
            v = Node::Xor(Box::new(v), Box::new(w));
        }
    }

    fn minus(&mut self) -> P<Node> {
        let mut v = self.xor()?;
        loop {
            self.skip_space();
            if self.peek() != b'-' {
                return Ok(v);
            }
            self.at += 1;
            let w = self.xor()?;
            v = Node::Minus(Box::new(v), Box::new(w));
        }
    }

    fn or(&mut self) -> P<Node> {
        let mut v = self.minus()?;
        loop {
            self.skip_space();
            if self.peek() != b'|' {
                return Ok(v);
            }
            self.at += 1;
            let m = self.modulator()?;
            let w = self.minus()?;
            v = Node::Or(m, Box::new(v), Box::new(w));
        }
    }
}

/// Logic of `t` for presence bitmask `v`, filling the tables of `#` nodes.
fn eval_logic(t: &mut Node, v: usize) -> bool {
    match t {
        Node::Or(_, a, b) => {
            let (x, y) = (eval_logic(a, v), eval_logic(b, v));
            x || y
        }
        Node::Minus(a, b) => {
            let (x, y) = (eval_logic(a, v), eval_logic(b, v));
            x && !y
        }
        Node::Xor(a, b) => {
            let (x, y) = (eval_logic(a, v), eval_logic(b, v));
            x != y
        }
        Node::And(_, a, b) => {
            let (x, y) = (eval_logic(a, v), eval_logic(b, v));
            x && y
        }
        Node::Count(a, _) | Node::Gc(a, _) => eval_logic(a, v),
        Node::Num(a, tab) => {
            let x = eval_logic(a, v);
            if let Some(tab) = tab {
                tab[v] = x;
            }
            x
        }
        Node::Arg(i) => v & (1 << *i) != 0,
        Node::Const(c) => *c > 0,
    }
}

fn size_tables(t: &mut Node, n: usize) {
    match t {
        Node::Or(_, a, b) | Node::And(_, a, b) | Node::Minus(a, b) | Node::Xor(a, b) => {
            size_tables(a, n);
            size_tables(b, n);
        }
        Node::Count(a, _) | Node::Gc(a, _) => size_tables(a, n),
        Node::Num(a, tab) => {
            if let Some(tab) = tab {
                *tab = vec![false; n];
            }
            size_tables(a, n);
        }
        Node::Arg(_) | Node::Const(_) => {}
    }
}

#[inline]
fn modulate(x: i64, y: i64, m: Modulator) -> i64 {
    match m {
        Modulator::Average => (x + y) >> 1,
        Modulator::Sum => x + y,
        Modulator::Subtract => (x - y).max(0),
        Modulator::Min => x.min(y),
        Modulator::Max => x.max(y),
        Modulator::Left => {
            if x == 0 {
                y
            } else {
                x
            }
        }
        Modulator::One => 1,
    }
}

/// Count of a k-mer under `t`, given its count in each table (0 = absent),
/// its presence bitmask and GC percent.
fn eval_count(t: &Node, cnt: &[i64], v: usize, gc: i64) -> i64 {
    match t {
        Node::Num(a, None) => (eval_count(a, cnt, v, gc) > 0) as i64,
        Node::Num(_, Some(tab)) => tab[v] as i64,
        Node::Or(m, a, b) => {
            let (x, y) = (eval_count(a, cnt, v, gc), eval_count(b, cnt, v, gc));
            if x == 0 {
                y
            } else if y == 0 {
                x
            } else {
                modulate(x, y, *m)
            }
        }
        Node::And(m, a, b) => {
            let (x, y) = (eval_count(a, cnt, v, gc), eval_count(b, cnt, v, gc));
            if x == 0 || y == 0 { 0 } else { modulate(x, y, *m) }
        }
        Node::Xor(a, b) => {
            let (x, y) = (eval_count(a, cnt, v, gc), eval_count(b, cnt, v, gc));
            if x == 0 && y != 0 {
                y
            } else if y == 0 && x != 0 {
                x
            } else {
                0
            }
        }
        Node::Minus(a, b) => {
            let (x, y) = (eval_count(a, cnt, v, gc), eval_count(b, cnt, v, gc));
            if x != 0 && y == 0 { x } else { 0 }
        }
        Node::Count(a, r) => count_filter(eval_count(a, cnt, v, gc), r),
        Node::Gc(a, r) => {
            for &(lo, hi) in r {
                if gc < lo {
                    return 0;
                } else if gc <= hi {
                    return eval_count(a, cnt, v, gc);
                }
            }
            0
        }
        Node::Arg(i) => cnt[*i],
        Node::Const(c) => *c,
    }
}

/// The largest count an expression can yield (an input count is at most
/// 65535). Sums (`|+`, `&+`) go past 32767, and FastK bins them where
/// they fall: only the table entries are clipped.
fn max_count(t: &Node) -> i64 {
    match t {
        Node::Num(..) => 1,
        Node::Or(m, a, b) | Node::And(m, a, b) => {
            let (x, y) = (max_count(a), max_count(b));
            match m {
                Modulator::Sum => x + y,
                Modulator::One => x.max(y).max(1),
                _ => x.max(y),
            }
        }
        Node::Xor(a, b) => max_count(a).max(max_count(b)),
        Node::Minus(a, _) | Node::Count(a, _) | Node::Gc(a, _) => max_count(a),
        Node::Arg(_) => u16::MAX as i64,
        Node::Const(c) => *c,
    }
}

/// FastK's lower bound on the counts an expression yields (the output
/// table's recorded minimum count), from the inputs' minimum counts.
fn eval_minimums(t: &Node, mins: &[i64]) -> i64 {
    match t {
        Node::Num(..) => 1,
        Node::Or(m, a, b) => {
            let (mut x, mut y) = (eval_minimums(a, mins), eval_minimums(b, mins));
            if y < x {
                x = y;
            }
            y = modulate(x, y, *m);
            x.min(y)
        }
        Node::And(m, a, b) => {
            let (x, y) = (eval_minimums(a, mins), eval_minimums(b, mins));
            if *m == Modulator::Left { x } else { modulate(x, y, *m) }
        }
        Node::Xor(a, b) => eval_minimums(a, mins).min(eval_minimums(b, mins)),
        Node::Minus(a, _) => eval_minimums(a, mins),
        Node::Count(a, r) => eval_minimums(a, mins).max(r.first().map_or(0, |x| x.0)),
        Node::Gc(a, _) => eval_minimums(a, mins),
        Node::Arg(i) => mins[*i],
        Node::Const(c) => *c,
    }
}

impl Expr {
    /// Parses an expression over `ntables` tables (letters `A`.. in order).
    /// Syntax errors are reported as Logex reports them.
    pub fn parse(s: &str, ntables: usize) -> Result<Expr> {
        let mut p = Parser { s: s.as_bytes(), at: 0, has_filter: false, no_mode: None, need_gc: false, uses: 0 };
        let res = p.or().and_then(|v| {
            if p.at < p.s.len() {
                Err((7, p.at))
            } else if let Some(at) = p.no_mode {
                Err((9, at))
            } else {
                Ok(v)
            }
        });
        let mut root = res.map_err(|(msg, at)| {
            Error::Invalid(format!(
                "Expression syntax error ({msg}):\n\n    {s}\n{:width$}^ {}",
                "",
                MESSAGES[msg],
                width = at + 4
            ))
        })?;
        let n = 1usize << ntables.min(MAX_TABLES);
        size_tables(&mut root, n);
        let mut logic = vec![false; n];
        for v in (0..n).rev() {
            logic[v] = eval_logic(&mut root, v);
        }
        let logical = matches!(root, Node::Num(_, Some(_)));
        let fast = (0..n).map(|v| if logic[v] { Fast::new(fold(&root, v)) } else { Fast::Const(0) }).collect();
        Ok(Expr { root, uses: p.uses, need_gc: p.need_gc, logic, logical, fast })
    }

    /// Bitmask of the tables the expression refers to (bit 0 = `A`).
    pub fn tables_used(&self) -> u32 {
        self.uses
    }

    /// The count the expression gives a k-mer with count `counts[i]` in
    /// table `i` (0 = absent) and GC percent `gc`; 0 = not selected.
    pub fn eval(&self, counts: &[u16], gc: u32) -> i64 {
        let mut v = 0usize;
        let mut cnt = [0i64; MAX_TABLES + 1];
        for (i, &c) in counts.iter().enumerate().take(MAX_TABLES + 1) {
            if c > 0 {
                v |= 1 << i;
                cnt[i] = c as i64;
            }
        }
        if v >= self.logic.len() || !self.logic[v] {
            return 0;
        }
        if self.logical { 1 } else { self.fast[v].eval(&cnt, v, gc as i64) }
    }
}

/// An output name and the expression that makes it: `name=expr`.
///
/// ```
/// # fn main() -> mmkt::Result<()> {
/// use mmkt::combine::{Assignment, Expr};
///
/// // the output path and the expression, given apart
/// let a = Assignment::new("out/both", Expr::parse("A &+ B", 2)?);
/// assert_eq!(a.expr.tables_used(), 0b11);
///
/// // or Logex's NAME=EXPR, as the command line takes them
/// let b = Assignment::parse("out/both.ktab = A &+ B", 2)?;
/// assert_eq!(b.name, std::path::Path::new("out/both")); // .ktab dropped
/// assert!(Assignment::parse("A &+ B", 2).is_err()); // no name
/// # Ok(()) }
/// ```
#[derive(Clone, Debug)]
pub struct Assignment {
    /// Output path prefix (`.ktab`, if given, is dropped).
    pub name: PathBuf,
    /// The expression.
    pub expr: Expr,
}

impl Assignment {
    /// An assignment writing `expr`'s result to `name` (a path prefix:
    /// `name.ktab`, `name.hist`; a trailing `.ktab` is dropped).
    pub fn new(name: impl Into<PathBuf>, expr: Expr) -> Assignment {
        let name = name.into();
        let name = match name.to_str().and_then(|s| s.strip_suffix(".ktab")) {
            Some(s) => PathBuf::from(s),
            None => name,
        };
        Assignment { name, expr }
    }

    /// Parses Logex's `name = expr` over `ntables` tables (the output path
    /// is everything before the first `=`).
    pub fn parse(s: &str, ntables: usize) -> Result<Assignment> {
        let (name, expr) = s.split_once('=').ok_or_else(|| Error::Invalid(format!("'{s}' is not an assignment (name=expr)")))?;
        let name = name.trim_end();
        let name = name.strip_suffix(".ktab").unwrap_or(name);
        Ok(Assignment { name: PathBuf::from(name), expr: Expr::parse(expr, ntables)? })
    }
}

/// What [`combine`] writes. The default writes tables only, on 4 threads.
///
/// | Logex | `CombineOptions` |
/// |---|---|
/// | (none) | `{ histogram: None, table: true, .. }` |
/// | `-h` | `{ histogram: Some(1..=32767), table: true, .. }` |
/// | `-h1:100` | `{ histogram: Some(1..=100), table: true, .. }` |
/// | `-H` | `{ histogram: Some(1..=32767), table: false, .. }` |
/// | `-T8` | `{ threads: 8, .. }` |
#[derive(Clone, Debug)]
pub struct CombineOptions {
    /// Histogram range of each output's `NAME.hist` (Logex `-h`/`-H`;
    /// [`MAX_COUNT`](crate::hist::MAX_COUNT) or above for all); `None`
    /// writes none. The end entries are open, as in every FastK histogram.
    pub histogram: Option<RangeInclusive<u32>>,
    /// Write each output's table (false = Logex `-H`: histograms only).
    pub table: bool,
    /// Threads (0 = all available, [`default_threads`](crate::default_threads)).
    /// Each output table has this many parts, as with Logex `-T`: part `t`
    /// holds the range of k-mers Logex's thread `t` would merge. (The
    /// threads share the work in smaller pieces, so a slow thread does not
    /// hold up the rest.) Default 4, Logex's.
    pub threads: usize,
}

impl Default for CombineOptions {
    fn default() -> Self {
        CombineOptions { histogram: None, table: true, threads: 4 }
    }
}

/// A piece of one output part's range: entries `from[i]..to[i]` of table
/// `i`, whose k-mers have the output prefixes `p0..p1`.
struct Unit {
    part: usize,
    /// its place among the part's units
    seq: usize,
    from: Vec<u64>,
    to: Vec<u64>,
    p0: usize,
    p1: usize,
}

/// How far one part's units are placed: units `0..placed` are written or
/// being written, so the next unit starts after their entries.
struct Chain {
    placed: usize,
    /// per output: the entries of units `0..placed`
    offset: Vec<u64>,
    /// per unit, if it ended before its place was known: its output
    waiting: Vec<Option<Held>>,
}

/// A unit's output held for its place: per output table, its entries and
/// their bytes.
type Held = (Vec<u64>, Vec<Vec<u8>>);

impl Chain {
    fn new(units: usize, nout: usize) -> Chain {
        Chain { placed: 0, offset: vec![0; nout], waiting: (0..units).map(|_| None).collect() }
    }
}

/// One unit's output to one table: encoded entries, written to the part
/// file once the unit's place in it is known, else held.
#[derive(Default)]
struct UnitOut {
    buf: Vec<u8>,
    /// entries so far
    n: u64,
    /// where `buf` goes in the part file, once the unit's place is known
    at: Option<u64>,
}

impl UnitOut {
    /// Bytes held between writes, once the place is known.
    const FLUSH: usize = 1 << 20;

    fn clear(&mut self) {
        self.buf.clear();
        self.n = 0;
        self.at = None;
    }

    /// Appends an entry: the k-mer `left`, left-aligned in its `kbyte`
    /// bytes, without its index bytes (its last `hbyte` bytes,
    /// big-endian), then the count.
    #[inline]
    fn push<C: Code>(&mut self, left: C, count: u16, hbyte: usize) {
        let s = C::BITS - 8 * hbyte as u32;
        let v = if s >= C::BITS { C::default() } else { left << s };
        let len = self.buf.len();
        if self.buf.capacity() - len < 32 {
            self.buf.reserve(Self::FLUSH);
        }
        // SAFETY: C::BYTES + 1 bytes from len (hbyte < C::BYTES) are within
        // the capacity (32 spare); the first len + hbyte + 2 are initialised.
        unsafe {
            let p = self.buf.as_mut_ptr().add(len);
            v.store_be(p);
            (p.add(hbyte) as *mut [u8; 2]).write_unaligned(count.to_le_bytes());
            self.buf.set_len(len + hbyte + 2);
        }
        self.n += 1;
    }
}

/// What the workers share to write the output parts.
struct OutCtx<'a> {
    files: &'a [Vec<File>],
    paths: &'a [Vec<PathBuf>],
    chains: &'a [(Mutex<Chain>, Condvar)],
    ebyte: usize,
    /// Bytes a unit holds before it waits for its place.
    cap: usize,
    failed: AtomicBool,
    /// The most bytes a unit held (for MMKT_TIMING).
    most: AtomicUsize,
}

impl OutCtx<'_> {
    /// Sets where `outs` go if `unit`'s place is known; with `wait`,
    /// waits until it is.
    fn place(&self, outs: &mut [UnitOut], unit: &Unit, wait: bool) -> Result<()> {
        if outs[0].at.is_some() {
            return Ok(());
        }
        let (m, cv) = &self.chains[unit.part];
        let mut c = m.lock().unwrap();
        while c.placed != unit.seq {
            if !wait {
                return Ok(());
            }
            if self.failed.load(Ordering::Relaxed) {
                return Err(Error::Invalid("Logex stopped: another thread failed".into()));
            }
            c = cv.wait(c).unwrap();
        }
        for (i, o) in outs.iter_mut().enumerate() {
            o.at = Some(PART_HEADER as u64 + c.offset[i] * self.ebyte as u64);
        }
        Ok(())
    }

    fn write(&self, i: usize, part: usize, o: &mut UnitOut) -> Result<()> {
        let at = o.at.expect("place known");
        self.files[i][part].write_all_at(&o.buf, at).at(&self.paths[i][part])?;
        o.at = Some(at + o.buf.len() as u64);
        o.buf.clear();
        Ok(())
    }

    /// Writes what `outs` hold if `unit`'s place is known, waiting for it
    /// if they hold more than the cap.
    fn flush(&self, outs: &mut [UnitOut], unit: &Unit) -> Result<()> {
        let held: usize = outs.iter().map(|o| o.buf.len()).sum();
        self.most.fetch_max(held, Ordering::Relaxed);
        self.place(outs, unit, held >= self.cap)?;
        if outs[0].at.is_some() {
            for (i, o) in outs.iter_mut().enumerate() {
                self.write(i, unit.part, o)?;
            }
        }
        Ok(())
    }

    /// Ends `unit`: if its place is known, writes the rest of its output
    /// and the output of the units after it that ended waiting for theirs;
    /// else leaves its output to the unit before it.
    fn finish(&self, outs: &mut [UnitOut], unit: &Unit) -> Result<()> {
        if outs.is_empty() {
            return Ok(());
        }
        let held: usize = outs.iter().map(|o| o.buf.len()).sum();
        self.most.fetch_max(held, Ordering::Relaxed);
        let (m, cv) = &self.chains[unit.part];
        let mut later = Vec::new();
        {
            let mut g = m.lock().unwrap();
            let c = &mut *g;
            if c.placed != unit.seq {
                let ns = outs.iter().map(|o| o.n).collect();
                let bufs = outs.iter_mut().map(|o| std::mem::take(&mut o.buf)).collect();
                c.waiting[unit.seq] = Some((ns, bufs));
                return Ok(());
            }
            for (i, o) in outs.iter_mut().enumerate() {
                if o.at.is_none() {
                    o.at = Some(PART_HEADER as u64 + c.offset[i] * self.ebyte as u64);
                }
                c.offset[i] += o.n;
            }
            c.placed += 1;
            while let Some((ns, bufs)) = c.waiting.get_mut(c.placed).and_then(Option::take) {
                for (i, (n, buf)) in ns.into_iter().zip(bufs).enumerate() {
                    later.push((i, PART_HEADER as u64 + c.offset[i] * self.ebyte as u64, buf));
                    c.offset[i] += n;
                }
                c.placed += 1;
            }
            cv.notify_all();
        }
        for (i, o) in outs.iter_mut().enumerate() {
            self.write(i, unit.part, o)?;
        }
        for (i, at, buf) in later {
            self.files[i][unit.part].write_all_at(&buf, at).at(&self.paths[i][unit.part])?;
        }
        Ok(())
    }

    /// Stops the other workers, waking any that wait for a place.
    fn fail(&self) {
        self.failed.store(true, Ordering::Relaxed);
        for (m, cv) in self.chains {
            let _c = m.lock();
            cv.notify_all();
        }
    }
}

/// Applies `assignments` to the merge of `tables` (all of one k, at most
/// [`MAX_TABLES`]), as Logex: writes each output's table (`<name>.ktab`
/// and parts) unless `opts.table` is false, and its histogram
/// (`<name>.hist`) if `opts.histogram` is set. Returns the histograms, one
/// per assignment (`None` without `opts.histogram`).
///
/// Every table must be referred to by some expression. Existing outputs
/// are replaced; an output that is one of the input tables is refused.
/// The output tables' stubs record the smallest count each expression can
/// give (Logex does the same). The tables' side files of true counts past
/// the cap ([`over`](crate::over)) are not carried over: the outputs have
/// none. See the [module docs](self) for an example.
pub fn combine(assignments: &[Assignment], tables: &[Table], opts: &CombineOptions) -> Result<Vec<Option<Histogram>>> {
    let threads = crate::util::threads_or_default(opts.threads);
    // k-mers decoded as codes of the first table's k (checked to be every
    // table's below)
    let k = tables.first().map_or(0, |t| t.k());
    crate::util::with_threads(threads, || with_code!(k, C => combine_here::<C>(assignments, tables, opts, threads)))?
}

fn combine_here<C: Code>(assignments: &[Assignment], tables: &[Table], opts: &CombineOptions, threads: usize) -> Result<Vec<Option<Histogram>>> {
    let histogram = opts.histogram.as_ref().map(|r| (*r.start(), *r.end()));
    let n = tables.len();
    if assignments.is_empty() {
        return Err(Error::Invalid("There must be at least one assignment argument".into()));
    }
    if n == 0 {
        return Err(Error::Invalid("There must be at least one table argument".into()));
    }
    if n > MAX_TABLES {
        return Err(Error::Invalid(format!("So sorry, but at most {MAX_TABLES} tables are possible.")));
    }
    let k = tables[0].k();
    if tables.iter().any(|t| t.k() != k) {
        return Err(Error::Invalid("K-mer tables do not involve the same K".into()));
    }
    let varg = assignments.iter().fold(0u32, |a, x| a | x.expr.uses);
    let s = if assignments.len() == 1 { "" } else { "s" };
    if varg >= 1 << n {
        return Err(Error::Invalid(format!("Expression{s} refer{} to tables not given", if s.is_empty() { "s" } else { "" })));
    }
    if varg < 1 << (n - 1) {
        return Err(Error::Invalid("There are tables not referred to by an expression".into()));
    }
    if varg != (1 << n) - 1 {
        let (e, d) = if s.is_empty() { ("Expression", "does") } else { ("Expressions", "do") };
        return Err(Error::Invalid(format!("{e} {d} not refer ta all the tables")));
    }
    if let Some((lo, hi)) = histogram
        && (lo < 1 || lo > hi)
    {
        return Err(Error::Invalid("Histogram range is invalid".into()));
    }
    let mut ph = crate::scatter::Phases::new();
    let timing = std::env::var_os("MMKT_TIMING").is_some();
    let exprs: Vec<&Expr> = assignments.iter().map(|a| &a.expr).collect();
    let fx: Vec<&FastkTable> = tables.iter().map(|t| t.as_fastk()).collect();

    // Output layout as Logex: the index bytes of the largest input, and
    // thread ranges cut at its quantiles, rounded down to a prefix; range
    // t is part t of every output table. So the k-mers of range t, in
    // every table, have the output prefixes pfx[t]..pfx[t+1].
    let pivot = (0..n).fold(0, |p, a| if fx[a].len() > fx[p].len() { a } else { p });
    let ibyte = fx[pivot].index_bytes();
    let kbyte = kmer_bytes(k);
    let hbyte = kbyte - ibyte;
    let ebyte = hbyte + 2;
    let pad = 8 * kbyte as u32 - 2 * k as u32;
    let prefix_of = |x: C| ((x << pad) >> (8 * hbyte as u32)).index();
    let boundary_at = |p: usize| fx.iter().map(|tab| tab.lower_bound(C::from_u64(p as u64) << (8 * hbyte as u32) >> pad)).collect::<Vec<u64>>();
    let ixlen = 1usize << (8 * ibyte);
    let mut ranges = vec![vec![0u64; n]; threads + 1];
    let mut pfx = vec![0usize; threads + 1];
    ranges[threads] = fx.iter().map(|t| t.len()).collect();
    pfx[threads] = ixlen;
    for t in 1..threads {
        let p = fx[pivot].len() * t as u64 / threads as u64;
        if p >= fx[pivot].len() {
            ranges[t] = ranges[threads].clone();
            pfx[t] = ixlen;
        } else {
            pfx[t] = fx[pivot].prefix_at(p);
            ranges[t] = boundary_at(pfx[t]);
        }
    }

    // Work units: each range cut into pieces of about UNIT of the pivot's
    // entries, again at prefixes, so each unit has its own slice of every
    // output's index. Worker w takes the units of part w in order, reading
    // each table straight through as Logex's thread w does (which the file
    // system's readahead needs); a worker that has finished its part takes
    // the next unit of the part with the most left, so a slow thread holds
    // up no range. A unit whose place in its part is not yet known (an
    // earlier unit of the part is still running) buffers its output until
    // it is.
    // (MMKT_LOGEX_UNIT sets the size, for tests on small tables)
    let unit_size = std::env::var("MMKT_LOGEX_UNIT").ok().and_then(|v| v.parse::<u64>().ok()).unwrap_or(1 << 20).max(1);
    // the cuts (prefixes) inside each part, from the pivot's index alone
    let mut cuts: Vec<Vec<usize>> = vec![Vec::new(); threads];
    for t in 0..threads {
        let (a, b) = (ranges[t][pivot], ranges[t + 1][pivot]);
        let m = (b - a).div_ceil(unit_size).max(1);
        let mut p0 = pfx[t];
        for j in 1..m {
            let p = fx[pivot].prefix_at(a + (b - a) * j / m).clamp(p0, pfx[t + 1]);
            if p != p0 {
                cuts[t].push(p);
                p0 = p;
            }
        }
    }
    // every table's entry at each cut, looked up in parallel (where a
    // table's index is narrower than the output's, a lookup searches its
    // part, which on a network file system waits for a read)
    let at: Vec<Vec<Vec<u64>>> = cuts.par_iter().map(|c| c.par_iter().map(|&p| boundary_at(p)).collect()).collect();
    let mut units: Vec<Unit> = Vec::new(); // in k-mer order
    let mut per_part = vec![0usize; threads];
    for t in 0..threads {
        let (mut from, mut p0) = (ranges[t].clone(), pfx[t]);
        let ends = at[t].iter().cloned().zip(cuts[t].iter().copied()).chain(std::iter::once((ranges[t + 1].clone(), pfx[t + 1])));
        for (to, p1) in ends {
            units.push(Unit { part: t, seq: per_part[t], from, to: to.clone(), p0, p1 });
            per_part[t] += 1;
            (from, p0) = (to, p1);
        }
    }
    // units[first[t] + s] is unit s of part t; next[t], part t's next unit
    let first: Vec<usize> = per_part.iter().scan(0, |a, &m| Some(std::mem::replace(a, *a + m))).collect();
    let next: Vec<AtomicUsize> = (0..threads).map(|_| AtomicUsize::new(0)).collect();
    // a unit of part `own` if any is left, else of the part with the most left
    let take = |own: usize| -> Option<usize> {
        loop {
            let left = |t: usize| per_part[t].saturating_sub(next[t].load(Ordering::Relaxed));
            let t = if left(own) > 0 { own } else { (0..threads).max_by_key(|&t| (left(t), std::cmp::Reverse(t)))? };
            if left(t) == 0 {
                return None;
            }
            let s = next[t].fetch_add(1, Ordering::Relaxed);
            if s < per_part[t] {
                return Some(first[t] + s);
            }
        }
    };

    // Workers keep bins only up to one past the largest count an expression
    // can give (all above are 0) and the full range is only made at the
    // end: a huge -hL:H then costs one histogram, not one per worker and
    // assignment.
    let top = exprs.iter().map(|e| max_count(&e.root)).max().unwrap_or(0).clamp(0, u32::MAX as i64 - 1) as u32;
    let work_range = histogram.map(|(lo, hi)| (lo, hi.min((top + 1).max(lo))));
    let hist_len = work_range.map_or(0, |(lo, hi)| (hi - lo) as usize + 3);
    // outputs: directories checked and old stubs removed before any work
    for a in assignments {
        check_output_dir(&fastk_path(&a.name, "hist"))?;
    }
    let mut paths = Vec::new();
    let mut files: Vec<Vec<File>> = Vec::new();
    if opts.table {
        for a in assignments {
            check_not_input(&fastk_path(&a.name, "ktab"), &fx)?;
        }
        for a in assignments {
            begin_output(&fastk_path(&a.name, "ktab"))?;
            remove_stale_parts(&a.name, "ktab", threads);
            let p = ktab_paths(&a.name, threads).1;
            files.push(p.iter().map(|path| File::create(path).at(path)).collect::<Result<_>>()?);
            paths.push(p);
        }
    }
    let nout = files.len();
    // Each output's stub as words: two of header, then the index, which
    // units fill in their own slices (as Logex, one index per output).
    let mut stubs: Vec<Vec<u64>> = (0..nout).map(|_| vec![0u64; 2 + ixlen]).collect();
    let slices: Vec<Mutex<Vec<&mut [u64]>>> = {
        let mut sl: Vec<Vec<&mut [u64]>> = (0..units.len()).map(|_| Vec::with_capacity(nout)).collect();
        for s in stubs.iter_mut() {
            let mut rest = &mut s[2..];
            for (u, unit) in units.iter().enumerate() {
                let (a, b) = std::mem::take(&mut rest).split_at_mut(unit.p1 - unit.p0);
                sl[u].push(a);
                rest = b;
            }
        }
        sl.into_iter().map(Mutex::new).collect()
    };
    let chains: Vec<(Mutex<Chain>, Condvar)> = per_part.iter().map(|&m| (Mutex::new(Chain::new(m, nout)), Condvar::new())).collect();
    let counts: Vec<AtomicU64> = (0..units.len() * nout).map(|_| AtomicU64::new(0)).collect();
    let ctx = OutCtx { files: &files, paths: &paths, chains: &chains, ebyte, cap: (512usize << 20) / threads, failed: AtomicBool::new(false), most: AtomicUsize::new(0) };
    let any = any_logic(&exprs, n);
    let need_gc = exprs.iter().any(|e| e.need_gc && !e.logical);
    ph.mark("c:setup");
    let t0 = std::time::Instant::now();
    let partials: Vec<Vec<Vec<i64>>> = (0..threads)
        .into_par_iter()
        .with_max_len(1)
        .map(|w| {
            let mut hist = vec![vec![0i64; hist_len]; exprs.len()];
            let mut cur: Vec<Stream<C>> = fx.iter().map(|t| Stream::new(t, 0, 0).own_files()).collect();
            let mut outs: Vec<UnitOut> = (0..nout).map(|_| UnitOut::default()).collect();
            let (mut done, mut busy) = (0usize, 0f64);
            while let Some(u) = take(w).filter(|_| !ctx.failed.load(Ordering::Relaxed)) {
                let ts = t0.elapsed().as_secs_f64();
                let unit = &units[u];
                let mut ix = std::mem::take(&mut *slices[u].lock().unwrap());
                outs.iter_mut().for_each(UnitOut::clear);
                let res = merge_range(&mut cur, &unit.from, &unit.to, &exprs, &any, need_gc, k, |i, x, c| {
                    if let Some((lo, hi)) = work_range {
                        let (lo, hi) = (lo as i64, hi as i64);
                        let h = &mut hist[i];
                        let nb = (hi - lo) as usize;
                        if exprs[i].logical {
                            h[0] += 1;
                            h[nb + 1] += 1;
                        } else if c >= hi {
                            h[nb] += 1;
                            h[nb + 2] += c;
                        } else if c <= lo {
                            h[0] += 1;
                            h[nb + 1] += c;
                        } else {
                            h[(c - lo) as usize] += 1;
                        }
                    }
                    if nout > 0 {
                        match ix[i].get_mut(prefix_of(x).wrapping_sub(unit.p0)) {
                            Some(e) => *e += 1,
                            None => return Err(Error::Invalid("An input table is not sorted".into())),
                        }
                        outs[i].push(x << pad, c.min(32767) as u16, hbyte);
                        if outs[i].buf.len() >= UnitOut::FLUSH {
                            ctx.flush(&mut outs, unit)?;
                        }
                    }
                    Ok(())
                })
                .and_then(|()| ctx.finish(&mut outs, unit));
                if let Err(e) = res {
                    ctx.fail();
                    return Err(e);
                }
                // the slices' running sums; earlier units' totals are added below
                for (i, s) in ix.iter_mut().enumerate() {
                    let mut acc = 0u64;
                    for v in s.iter_mut() {
                        acc += *v;
                        *v = acc;
                    }
                    counts[u * nout + i].store(outs[i].n, Ordering::Relaxed);
                }
                done += 1;
                busy += t0.elapsed().as_secs_f64() - ts;
            }
            if timing {
                eprintln!("  c:worker {w:>2} units {done:4} busy {busy:7.3} end {:7.3}", t0.elapsed().as_secs_f64());
            }
            Ok(hist)
        })
        .collect::<Result<_>>()?;
    if timing {
        eprintln!("  c:units {} in {threads} parts, most buffered {} MB", units.len(), ctx.most.load(Ordering::Relaxed) >> 20);
    }
    ph.mark("c:merge");

    let mut result = Vec::with_capacity(assignments.len());
    if opts.table {
        // part headers: k and the part's entries
        for (i, fs) in files.iter().enumerate() {
            for (t, f) in fs.iter().enumerate() {
                let c = chains[t].0.lock().unwrap();
                debug_assert_eq!(c.placed, per_part[t]);
                let mut head = [0u8; PART_HEADER];
                head[..4].copy_from_slice(&(k as i32).to_le_bytes());
                head[4..].copy_from_slice(&(c.offset[i] as i64).to_le_bytes());
                f.write_all_at(&head, 0).at(&paths[i][t])?;
            }
        }
        drop(files);
        // the index: each unit's running sums, plus the entries before it
        let mut adds: Vec<(&mut [u64], u64)> = Vec::new();
        for (i, s) in stubs.iter_mut().enumerate() {
            let mut rest = &mut s[2..];
            let mut off = 0u64;
            for (u, unit) in units.iter().enumerate() {
                let (a, b) = std::mem::take(&mut rest).split_at_mut(unit.p1 - unit.p0);
                if off > 0 && !a.is_empty() {
                    adds.push((a, off));
                }
                off += counts[u * nout + i].load(Ordering::Relaxed);
                rest = b;
            }
        }
        adds.into_par_iter().for_each(|(s, off)| s.iter_mut().for_each(|v| *v += off));
        let mins: Vec<i64> = fx.iter().map(|t| t.min_count() as i64).collect();
        stubs.par_iter_mut().zip(assignments).try_for_each(|(s, a)| {
            let minval = eval_minimums(&a.expr.root, &mins) as i32;
            // the header's four i32s, as two words
            s[0] = (k as u32 as u64) | ((threads as u32 as u64) << 32);
            s[1] = (minval as u32 as u64) | ((ibyte as u32 as u64) << 32);
            if cfg!(target_endian = "big") {
                s.iter_mut().for_each(|v| *v = v.to_le());
            }
            // SAFETY: the bytes of initialised u64s, read-only, while s lives
            let bytes = unsafe { std::slice::from_raw_parts(s.as_ptr() as *const u8, 8 * s.len()) };
            write_atomic(&fastk_path(&a.name, "ktab"), bytes)
        })?;
        ph.mark("c:stubs");
    }
    for (i, a) in assignments.iter().enumerate() {
        result.push(match histogram {
            Some((lo, hi)) => {
                let mut w = vec![0i64; hist_len];
                for p in &partials {
                    w.iter_mut().zip(&p[i]).for_each(|(x, y)| *x += y);
                }
                let wb = hist_len - 3;
                let (ilow, ihigh) = (w[wb + 1], w[wb + 2]);
                let nb = (hi - lo) as usize;
                let mut h: Vec<i64> = Vec::new();
                if h.try_reserve_exact(nb + 3).is_err() {
                    return Err(Error::Invalid("Out of memory (Allocating histogram)".into()));
                }
                h.extend_from_slice(&w[..=wb]);
                h.resize(nb + 1, 0);
                let hist = Histogram::from_parts(k, lo, hi, h, ilow, ihigh);
                hist.write(&a.name)?;
                Some(hist)
            }
            None => None,
        });
    }
    ph.mark("c:hists");
    Ok(result)
}

/// The presence masks (of `n` tables) that some expression may select.
fn any_logic(exprs: &[&Expr], n: usize) -> Vec<bool> {
    let mut any = vec![false; 1 << n];
    for e in exprs {
        any.iter_mut().zip(&e.logic).for_each(|(a, &b)| *a |= b);
    }
    any
}

/// Merges entries `from[i]..to[i]` of every table (read by `cur[i]`) in
/// k-mer order, calling `out(assignment, kmer, count)` for each selected
/// k-mer. `any` is [`any_logic`]; `need_gc`, whether an expression needs
/// GC percents.
#[allow(clippy::too_many_arguments)]
fn merge_range<C: Code>(
    cur: &mut [Stream<C>],
    from: &[u64],
    to: &[u64],
    exprs: &[&Expr],
    any: &[bool],
    need_gc: bool,
    k: usize,
    mut out: impl FnMut(usize, C, i64) -> Result<()>,
) -> Result<()> {
    let n = cur.len();
    for (i, c) in cur.iter_mut().enumerate() {
        c.reset(from[i], to[i]);
    }
    let mut cnt = [0i64; MAX_TABLES + 1];
    // the outputs of k-mer x, in the tables of mask v with counts cnt
    let mut emit = |v: usize, x: C, cnt: &[i64]| -> Result<()> {
        let gc = if need_gc { gc_percent(x, k) } else { 0 };
        for (a, e) in exprs.iter().enumerate() {
            if !e.logic[v] {
                continue;
            }
            let c = if e.logical { 1 } else { e.fast[v].eval(cnt, v, gc) };
            if c > 0 {
                out(a, x, c)?;
            }
        }
        Ok(())
    };
    if n == 2 {
        // a plain two-way merge; a table's tail is skipped if no
        // expression selects k-mers in it alone
        let (a, b) = cur.split_at_mut(1);
        let (a, b) = (&mut a[0], &mut b[0]);
        while a.live() && b.live() {
            let ((x, c), (y, d)) = (a.head(), b.head());
            if x < y {
                if any[1] {
                    emit(1, x, &[c as i64, 0])?;
                }
                a.advance();
            } else if y < x {
                if any[2] {
                    emit(2, y, &[0, d as i64])?;
                }
                b.advance();
            } else {
                if any[3] {
                    emit(3, x, &[c as i64, d as i64])?;
                }
                a.advance();
                b.advance();
            }
        }
        while any[1] && a.live() {
            let (x, c) = a.head();
            emit(1, x, &[c as i64, 0])?;
            a.advance();
        }
        while any[2] && b.live() {
            let (y, d) = b.head();
            emit(2, y, &[0, d as i64])?;
            b.advance();
        }
        return Ok(());
    }
    loop {
        let mut best = !C::default();
        let mut v = 0usize;
        for (i, c) in cur.iter().enumerate() {
            if c.live() {
                let x = c.head().0;
                if x < best || v == 0 {
                    best = x;
                    v = 1 << i;
                } else if x == best {
                    v |= 1 << i;
                }
            }
        }
        if v == 0 {
            return Ok(());
        }
        if any[v] {
            for i in 0..n {
                cnt[i] = if v & (1 << i) != 0 { cur[i].head().1 as i64 } else { 0 };
            }
            emit(v, best, &cnt)?;
        }
        for (i, c) in cur.iter_mut().enumerate() {
            if v & (1 << i) != 0 {
                c.advance();
            }
        }
    }
}

/// GC percent of a k-mer, rounded down (as Logex).
fn gc_percent<C: Code>(x: C, k: usize) -> i64 {
    100 * x.gc() as i64 / k as i64
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ev(s: &str, n: usize, counts: &[u16]) -> i64 {
        Expr::parse(s, n).unwrap().eval(counts, 50)
    }

    #[test]
    fn operators() {
        assert_eq!(ev("A &. B", 2, &[3, 5]), 3);
        assert_eq!(ev("A &. B", 2, &[3, 0]), 0);
        assert_eq!(ev("A |. B", 2, &[0, 5]), 5);
        assert_eq!(ev("A &+ B", 2, &[3, 5]), 8);
        assert_eq!(ev("A &- B", 2, &[3, 5]), 0);
        assert_eq!(ev("B &- A", 2, &[3, 5]), 2);
        assert_eq!(ev("A &* B", 2, &[3, 6]), 4);
        assert_eq!(ev("A |< B |< C", 3, &[3, 6, 2]), 2);
        assert_eq!(ev("A - B", 2, &[3, 0]), 3);
        assert_eq!(ev("A - B", 2, &[3, 1]), 0);
        assert_eq!(ev("A ^ B", 2, &[3, 1]), 0);
        assert_eq!(ev("A ^ B", 2, &[0, 1]), 1);
        assert_eq!(ev("A[5-10]", 1, &[7]), 7);
        assert_eq!(ev("A[5-10]", 1, &[11]), 0);
        assert_eq!(ev("A[-3, 8-]", 1, &[2]), 2);
        assert_eq!(ev("A[-3, 8-]", 1, &[9]), 9);
        assert_eq!(ev("A[-3, 8-]", 1, &[5]), 0);
        assert_eq!(ev("#A |+ #B |+ #C", 3, &[3, 0, 9]), 2);
        assert_eq!(ev("#(A & B)", 2, &[3, 9]), 1);
        assert_eq!(ev("(A |> B)[-3]", 2, &[1, 2]), 2);
        // precedence: & over ^ over - over |
        assert_eq!(ev("A |. B &. C", 3, &[1, 1, 0]), 1);
        assert_eq!(ev("A |. B &. C", 3, &[0, 1, 0]), 0);
        assert_eq!(ev("A - B ^ C", 3, &[1, 1, 1]), 1);
    }

    #[test]
    fn syntax_errors() {
        for (s, code) in [("A & B", 9), ("A &! B", 10), ("A &x B", 8), ("(A", 2), ("A &.", 4), ("A $ B", 7), ("A[5 6]", 5), ("(A & B)[3]", 3)] {
            let e = Expr::parse(s, 2).unwrap_err().to_string();
            assert!(e.contains(&format!("({code})")), "{s}: {e}");
        }
        // as FastK: a modeless operator is fine under # even when filtered
        assert!(Expr::parse("#(A & B)[3]", 2).is_ok());
    }

    #[test]
    fn folded_counts_match_the_tree() {
        let exprs = [
            "A &. B", "A |+ B", "A - B", "A ^ B", "A &- B", "B &- A", "A &* B", "A &< B", "A |> B", "A |. B",
            "(A |> B |> C)[-3]", "#A |+ #B |+ #C", "#(A & B)", "A[5-10,20-]", "A{40-60}", "(A |. B){0-30,70-}",
            "A |< B &+ C", "A[3]", "C - (A |. B)", "(A &+ B) &+ C", "A[-2] ^ B[3-]", "#(A & B & C)", "A |* B",
            "(A - B)[7-]", "#(A |+ B[2-])[1]", "A &+ B[2-]", "(A |- B) &. C", "#(A ^ B) |+ C[4-]", "(A ^ B) - #C",
            "(A &> B)[2-6]{20-80} |< C", "#(A - B)[1] &+ (B |. C)",
        ];
        let vals = [0i64, 1, 2, 3, 5, 7, 10, 32767];
        for s in exprs {
            let e = Expr::parse(s, 3).unwrap();
            for v in 0..8usize {
                if !e.logic[v] {
                    continue;
                }
                for &x in &vals {
                    for &y in &vals {
                        for &z in &vals {
                            let mut cnt = [x, y, z];
                            for (i, c) in cnt.iter_mut().enumerate() {
                                if v & (1 << i) == 0 {
                                    *c = 0;
                                }
                            }
                            for gc in [0, 25, 50, 75, 100] {
                                assert_eq!(e.fast[v].eval(&cnt, v, gc), eval_count(&e.root, &cnt, v, gc), "{s}: mask {v}, counts {cnt:?}, gc {gc}");
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn gc() {
        // acgt: c and g are GC
        assert_eq!(gc_percent(0b00_01_10_11u64, 4), 50);
        assert_eq!(gc_percent(0b01_01_01_01_01u64, 5), 100);
        assert_eq!(gc_percent(0u64, 5), 0);
        // 40 bases, c then t alternating: half GC; all g: 100
        let ct = (0..20).fold(0u128, |a, _| (a << 4) | 0b01_11);
        assert_eq!(gc_percent(ct, 40), 50);
        assert_eq!(gc_percent(u128::MAX / 3 * 2 >> 48, 40), 100);
        assert_eq!(gc_percent(u128::MAX / 3 * 2, 64), 100);
        assert_eq!(gc_percent(u128::MAX, 63), 0);
    }
}
