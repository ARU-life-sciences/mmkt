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
use std::io::{Seek, SeekFrom, Write};
use std::ops::RangeInclusive;
use std::path::PathBuf;

use rayon::prelude::*;

use crate::error::IoContext;
use crate::fastk::ktab::{kmer_bytes, Stream};
use crate::hist::MAX_COUNT;
use crate::fastk::{begin_output, check_not_input, check_output_dir, fastk_path, ktab_paths, remove_stale_parts, write_atomic, FastkTable};
use crate::hist::Histogram;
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
        Node::Arg(_) => {}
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
        Node::Count(a, r) => {
            let x = eval_count(a, cnt, v, gc);
            for &(lo, hi) in r {
                if x < lo {
                    return 0;
                } else if x <= hi {
                    return x;
                }
            }
            0
        }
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
        Ok(Expr { root, uses: p.uses, need_gc: p.need_gc, logic, logical })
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
        if self.logical { 1 } else { eval_count(&self.root, &cnt, v, gc as i64) }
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
    /// [`MAX_COUNT`] or above for all); `None` writes none. The end entries
    /// are open, as in every FastK histogram.
    pub histogram: Option<RangeInclusive<u32>>,
    /// Write each output's table (false = Logex `-H`: histograms only).
    pub table: bool,
    /// Threads (0 = all available, [`default_threads`](crate::default_threads)).
    /// Each thread merges one range of k-mers and writes it as one part
    /// file, so each output table has this many parts, as with Logex `-T`.
    /// Default 4, Logex's.
    pub threads: usize,
}

impl Default for CombineOptions {
    fn default() -> Self {
        CombineOptions { histogram: None, table: true, threads: 4 }
    }
}

/// Per-thread results.
struct Partial {
    /// per assignment: bins low..=high, then instances <= low, >= high
    hist: Vec<Vec<i64>>,
    /// per assignment: entries per output prefix
    prefix: Vec<Vec<u64>>,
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
/// give (Logex does the same). See the [module docs](self) for an example.
pub fn combine(assignments: &[Assignment], tables: &[Table], opts: &CombineOptions) -> Result<Vec<Option<Histogram>>> {
    let threads = crate::util::threads_or_default(opts.threads);
    crate::util::with_threads(threads, || combine_here(assignments, tables, opts, threads))?
}

fn combine_here(assignments: &[Assignment], tables: &[Table], opts: &CombineOptions, threads: usize) -> Result<Vec<Option<Histogram>>> {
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
    let exprs: Vec<&Expr> = assignments.iter().map(|a| &a.expr).collect();
    let fx: Vec<&FastkTable> = tables.iter().map(|t| t.as_fastk()).collect();

    // Output layout as Logex: the index bytes of the largest input, and
    // thread ranges cut at its quantiles, rounded down to a prefix.
    let pivot = (0..n).fold(0, |p, a| if fx[a].len() > fx[p].len() { a } else { p });
    let ibyte = fx[pivot].index_bytes();
    let kbyte = kmer_bytes(k);
    let hbyte = kbyte - ibyte;
    let pad = 8 * kbyte as u32 - 2 * k as u32;
    let prefix_of = |x: u64| ((x << pad) >> (8 * hbyte)) as usize;
    let mut ranges = vec![vec![0u64; n]; threads + 1];
    ranges[threads] = fx.iter().map(|t| t.len()).collect();
    for t in 1..threads {
        let p = fx[pivot].len() * t as u64 / threads as u64;
        if p >= fx[pivot].len() {
            ranges[t] = ranges[threads].clone();
        } else {
            let x = fx[pivot].entry(p).0;
            let boundary = (prefix_of(x) as u64) << (8 * hbyte) >> pad;
            ranges[t] = fx.iter().map(|tab| tab.lower_bound(boundary)).collect();
        }
    }

    // Counts stop at 32767, so workers keep bins up to 32768 at most (all
    // above are 0) and the full range is only made at the end: a huge
    // -hL:H then costs one histogram, not one per worker and assignment.
    let work_range = histogram.map(|(lo, hi)| (lo, hi.min(MAX_COUNT as u32 + 1)));
    let hist_len = work_range.map_or(0, |(lo, hi)| (hi - lo) as usize + 3);
    // outputs: directories checked and old stubs removed before any work
    for a in assignments {
        check_output_dir(&fastk_path(&a.name, "hist"))?;
    }
    let mut outs = Vec::new();
    if opts.table {
        for a in assignments {
            check_not_input(&fastk_path(&a.name, "ktab"), &fx)?;
        }
        for a in assignments {
            begin_output(&fastk_path(&a.name, "ktab"))?;
            remove_stale_parts(&a.name, "ktab", threads);
            outs.push(ktab_paths(&a.name, threads).1);
        }
    }
    let outs = &outs;
    let partials: Vec<Partial> = (0..threads)
        .into_par_iter()
        .map(|t| {
            let mut files = Vec::new();
            if opts.table {
                for o in outs {
                    let path = &o[t];
                    let mut f = std::io::BufWriter::with_capacity(1 << 20, File::create(path).at(path)?);
                    f.write_all(&(k as i32).to_le_bytes()).at(path)?;
                    f.write_all(&0i64.to_le_bytes()).at(path)?;
                    files.push(f);
                }
            }
            let mut part = Partial {
                hist: vec![vec![0i64; hist_len]; exprs.len()],
                prefix: vec![vec![0u64; if opts.table { 1 << (8 * ibyte) } else { 0 }]; exprs.len()],
            };
            let mut nels = vec![0i64; exprs.len()];
            merge_range(&fx, &ranges[t], &ranges[t + 1], &exprs, k, |i, x, c| {
                if let Some((lo, hi)) = work_range {
                    let (lo, hi) = (lo as i64, hi as i64);
                    let h = &mut part.hist[i];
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
                if opts.table {
                    let be = (x << pad).to_be_bytes();
                    let f = &mut files[i];
                    f.write_all(&be[8 - hbyte..]).at(&outs[i][t])?;
                    f.write_all(&(c.min(32767) as u16).to_le_bytes()).at(&outs[i][t])?;
                    part.prefix[i][prefix_of(x)] += 1;
                    nels[i] += 1;
                }
                Ok(())
            })?;
            for (i, f) in files.into_iter().enumerate() {
                let path = &outs[i][t];
                let mut f = f.into_inner().map_err(|e| Error::io(path, e.into_error()))?;
                f.seek(SeekFrom::Start(4)).at(path)?;
                f.write_all(&nels[i].to_le_bytes()).at(path)?;
            }
            Ok(part)
        })
        .collect::<Result<_>>()?;

    let mut result = Vec::with_capacity(assignments.len());
    let mins: Vec<i64> = fx.iter().map(|t| t.min_count() as i64).collect();
    for (i, a) in assignments.iter().enumerate() {
        if opts.table {
            let mut index = vec![0u64; 1 << (8 * ibyte)];
            for p in &partials {
                index.iter_mut().zip(&p.prefix[i]).for_each(|(x, y)| *x += y);
            }
            let mut acc = 0u64;
            let mut s = Vec::with_capacity(16 + 8 * index.len());
            let minval = eval_minimums(&a.expr.root, &mins) as i32;
            for v in [k as i32, threads as i32, minval, ibyte as i32] {
                s.extend_from_slice(&v.to_le_bytes());
            }
            for v in &index {
                acc += v;
                s.extend_from_slice(&(acc as i64).to_le_bytes());
            }
            let stub = fastk_path(&a.name, "ktab");
            write_atomic(&stub, &s)?;
        }
        result.push(match histogram {
            Some((lo, hi)) => {
                let mut w = vec![0i64; hist_len];
                for p in &partials {
                    w.iter_mut().zip(&p.hist[i]).for_each(|(x, y)| *x += y);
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
    Ok(result)
}

/// Merges entries `from[i]..to[i]` of every table in k-mer order, calling
/// `out(assignment, kmer, count)` for each selected k-mer.
fn merge_range(
    tabs: &[&FastkTable],
    from: &[u64],
    to: &[u64],
    exprs: &[&Expr],
    k: usize,
    mut out: impl FnMut(usize, u64, i64) -> Result<()>,
) -> Result<()> {
    let n = tabs.len();
    let mut cur: Vec<Stream> = (0..n).map(|i| Stream::new(tabs[i], from[i], to[i])).collect();
    let mut any = vec![false; 1 << n];
    for e in exprs {
        any.iter_mut().zip(&e.logic).for_each(|(a, &b)| *a |= b);
    }
    let need_gc = exprs.iter().any(|e| e.need_gc && !e.logical);
    let mut cnt = [0i64; MAX_TABLES + 1];
    loop {
        let mut best = u64::MAX;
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
            let gc = if need_gc { gc_percent(best, k) } else { 0 };
            for (a, e) in exprs.iter().enumerate() {
                if !e.logic[v] {
                    continue;
                }
                let c = if e.logical { 1 } else { eval_count(&e.root, &cnt, v, gc) };
                if c > 0 {
                    out(a, best, c)?;
                }
            }
        }
        for (i, c) in cur.iter_mut().enumerate() {
            if v & (1 << i) != 0 {
                c.advance();
            }
        }
    }
}

/// GC percent of a k-mer, rounded down (as Logex).
fn gc_percent(x: u64, k: usize) -> i64 {
    let m = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let gc = ((x ^ (x >> 1)) & 0x5555_5555_5555_5555 & m).count_ones() as i64;
    100 * gc / k as i64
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
    fn gc() {
        // acgt: c and g are GC
        assert_eq!(gc_percent(0b00_01_10_11, 4), 50);
        assert_eq!(gc_percent(0b01_01_01_01_01, 5), 100);
        assert_eq!(gc_percent(0, 5), 0);
    }
}
