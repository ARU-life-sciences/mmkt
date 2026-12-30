//! `mmkt compat CMD ARGS...`: FastK command lines, with FastK's own
//! arguments, defaults, outputs and messages. CMD is mmkt's name for the
//! FastK program: count (FastK), hist (Histex), table (Tabex), prof
//! (Profex), combine (Logex), merge (Fastmerge).

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use anyhow::bail;
use mmkt::{HistStyle, HistOptions, Histogram, ProfStyle, Profiles, Table, TableStyle};

/// The commands `mmkt compat` takes.
pub const COMMANDS: [&str; 6] = ["count", "hist", "table", "prof", "combine", "merge"];

/// Runs `mmkt compat CMD ARGS...` (CMD one of [`COMMANDS`]).
pub fn run(cmd: &str, args: &[String]) -> anyhow::Result<ExitCode> {
    match cmd {
        "count" => fastk(args),
        "hist" => histex(args),
        "table" => tabex(args),
        "prof" => profex(args),
        "combine" => logex(args),
        "merge" => fastmerge(args),
        _ => unreachable!(),
    }
}

/// FastK's output prefix for an input: its directory and its name without
/// a sequence-file extension (FastK's list, plus a few it does not read).
pub fn default_prefix(input: &Path) -> PathBuf {
    let s = input.to_string_lossy();
    let (dir, base) = match s.rfind('/') {
        Some(i) => (&s[..i.max(1)], &s[i + 1..]),
        None => (".", &s[..]),
    };
    const SUFFIXES: [&str; 17] = [
        ".cram", ".bam", ".sam", ".db", ".dam", ".fastq", ".fasta", ".fq", ".fa", ".fastq.gz", ".fasta.gz",
        ".fq.gz", ".fa.gz", ".fna", ".fna.gz", ".fq.zst", ".fa.zst",
    ];
    let lower = base.to_ascii_lowercase();
    let mut root = None;
    for suf in SUFFIXES {
        if lower.len() > suf.len() && lower.ends_with(suf) {
            root = Some(&base[..base.len() - suf.len()]);
            break;
        }
    }
    let root = root.unwrap_or_else(|| match base.rfind('.') {
        Some(i) if i > 0 => &base[..i],
        _ => base,
    });
    Path::new(dir).join(root)
}

/// FastK's `PathTo(N)` + `Root(N, "")`: `-N` is used as given, but (as
/// Fastmerge) a name with no file part or ending in an output extension is
/// refused rather than giving `od/.hist` or `foo.ktab.hist`.
fn n_prefix(n: &str) -> anyhow::Result<PathBuf> {
    let (dir, root) = match n.rfind('/') {
        Some(i) => (&n[..i.max(1)], &n[i + 1..]),
        None => (".", n),
    };
    if root.is_empty() {
        bail!("Output name {n} has no file name after the directory");
    }
    if [".hist", ".ktab", ".prof"].iter().any(|e| root.ends_with(e)) {
        bail!("Output name cannot have a .hist, .ktab, or .prof suffix ({n})");
    }
    Ok(Path::new(dir).join(root))
}

/// The output prefix of a native command: `out` with one output extension
/// (.hist, .ktab, .prof) dropped, else the first input's root; reading
/// stdin needs an explicit name.
pub fn out_prefix(out: Option<&Path>, inputs: &[PathBuf]) -> anyhow::Result<PathBuf> {
    match out {
        Some(o) => {
            let s = o.to_string_lossy();
            if s.ends_with('/') || o.file_name().is_none() {
                bail!("output name {s} has no file name");
            }
            for e in [".hist", ".ktab", ".prof"] {
                if let Some(r) = s.strip_suffix(e).filter(|r| !r.is_empty() && !r.ends_with('/')) {
                    return Ok(PathBuf::from(r));
                }
            }
            Ok(o.to_path_buf())
        }
        None if inputs[0] == Path::new("-") => bail!("reading stdin: give an output name with --out"),
        None => Ok(default_prefix(&inputs[0])),
    }
}

/// The specific part of an mmkt error, for appending to FastK's message.
fn cause(e: &mmkt::Error) -> String {
    match e {
        mmkt::Error::Io { source, .. } => source.to_string(),
        mmkt::Error::Format { msg, .. } => msg.clone(),
        e => e.to_string(),
    }
}

/// FastK's `ARG_POSITIVE` on the option `arg` (`-T8`): the integer after
/// the letter, with FastK's messages. Values above i32 are refused (FastK
/// reads them into an int and wraps).
fn positive(arg: &str, what: &str) -> anyhow::Result<i64> {
    let (letter, val) = (arg.chars().nth(1).unwrap_or('?'), arg.get(2..).unwrap_or(""));
    let v: i64 = match strtol(val) {
        (Some(v), "") => v,
        _ => bail!("-{letter} '{val}' argument is not an integer"),
    };
    if v <= 0 {
        bail!("{what} must be positive ({v})");
    }
    if v > i32::MAX as i64 {
        bail!("{what} is out of range ({v})");
    }
    if letter == 'T' && v > MAX_THREADS {
        bail!("{what} must be at most {MAX_THREADS} ({v})");
    }
    Ok(v)
}

/// FastK's `-bc<int>` (`arg`, which starts `-b`): FastK takes `-b` as a
/// letter whose value must start with `c`, and reads the rest with
/// `ARG_NON_NEGATIVE` as if the option were `-c<int>`, hence its messages.
/// Values above i32 are refused (FastK reads them into an int and wraps).
fn bar_code(arg: &str) -> anyhow::Result<usize> {
    let Some(val) = arg.strip_prefix("-bc") else {
        bail!("\n-{arg} is not a legal optional argument");
    };
    let v: i64 = match strtol(val) {
        (Some(v), "") => v,
        _ => bail!("-c '{val}' argument is not an integer"),
    };
    if v < 0 {
        bail!("Bar code prefiex must be non-negative ({v})");
    }
    if v > i32::MAX as i64 {
        bail!("Bar code prefiex is out of range ({v})");
    }
    Ok(v as usize)
}

/// The most threads the shim accepts (FastK takes any int; thousands of
/// threads mean thousands of part files and per-thread buffers).
const MAX_THREADS: i64 = 4096;

/// C's `strtol(s, &end, 10)`: leading blanks, a sign and digits; the value
/// (None when there are no digits) and the rest.
fn strtol(s: &str) -> (Option<i64>, &str) {
    let t = s.trim_start_matches([' ', '\t', '\n', '\r', '\x0b', '\x0c']);
    let b = t.as_bytes();
    let sign = usize::from(matches!(b.first(), Some(b'+' | b'-')));
    let digits = b[sign..].iter().take_while(|c| c.is_ascii_digit()).count();
    if digits == 0 {
        return (None, s);
    }
    let v = t[..sign + digits].parse::<i64>().unwrap_or(if b[0] == b'-' { i64::MIN } else { i64::MAX });
    (Some(v), &t[sign + digits..])
}

fn flags(arg: &str, allowed: &str, set: &mut Vec<char>) -> anyhow::Result<()> {
    for c in arg[1..].chars() {
        if !allowed.contains(c) {
            bail!("-{c} is an illegal option");
        }
        set.push(c);
    }
    Ok(())
}

fn fastk(args: &[String]) -> anyhow::Result<ExitCode> {
    let (mut k, mut threads, mut table, mut profile) = (40usize, 4usize, 0i64, false);
    let mut k_given = false;
    let mut skip = 0;
    let mut memory = None;
    let mut temp: Option<PathBuf> = None;
    let mut out: Option<String> = None;
    let mut against: Option<String> = None;
    let mut set = Vec::new();
    let mut inputs = Vec::new();
    for a in args {
        if !a.starts_with('-') || a.len() < 2 {
            inputs.push(PathBuf::from(a));
            continue;
        }
        let rest = &a[2..];
        match a.as_bytes()[1] {
            b'k' => {
                k = positive(a, "K-mer length")? as usize;
                k_given = true;
            }
            b'T' => threads = positive(a, "Number of threads")? as usize,
            b'M' => memory = Some((positive(a, "GB of memory for sorting step")? as usize) << 30),
            b'N' => out = Some(rest.to_string()),
            b'P' => temp = (!rest.is_empty()).then(|| PathBuf::from(rest)),
            b'b' => skip = bar_code(a)?,
            b'p' if rest.starts_with(':') => against = Some(rest[1..].to_string()),
            b't' if !rest.is_empty() && !rest.starts_with(|c: char| c.is_ascii_alphabetic()) => {
                table = positive(a, "Cutoff for k-mer table")?
            }
            _ => flags(a, "vcpt", &mut set)?,
        }
    }
    if set.contains(&'t') && table == 0 {
        table = 1;
    }
    if set.contains(&'p') {
        profile = true;
    }
    if inputs.is_empty() {
        eprintln!(
            "\nUsage: mmkt compat count [-k<int(40)>] [-t[<int(1)>]] [-p[:<table>[.ktab]]] [-c] [-bc<int>]\n                         \
             [-v] [-N<path_name>] [-P<dir($TMPDIR)>] [-M<int(12)>] [-T<int(4)>]\n                         \
             <source>[.f[ast][aq][.gz]] ...\n\n       FastK's command line (see 'mmkt compat --help').\n"
        );
        return Ok(ExitCode::FAILURE);
    }
    // -c: homopolymer compression; -bc: a prefix of each sequence ignored
    let io = crate::Io { reference: None, temp: temp.as_deref(), hoco: set.contains(&'c'), skip };
    let inputs: Vec<PathBuf> = inputs.into_iter().map(resolve_input).collect::<anyhow::Result<_>>()?;
    let prefix = match &out {
        Some(n) => n_prefix(n)?,
        None if inputs[0] == Path::new("-") => bail!("Reading stdin: give an output name with -N"),
        None => default_prefix(&inputs[0]),
    };
    if let Some(t) = against {
        // as FastK: -p:TABLE makes only profiles, overriding -t; unlike
        // FastK, k defaults to the table's rather than 40
        let k = k_given.then_some(k);
        crate::profile_against(&inputs, Path::new(&t), k, threads, Some(threads), &prefix, set.contains(&'v'), io)?;
        return Ok(ExitCode::SUCCESS);
    }
    let table = (table > 0).then(|| table.min(u16::MAX as i64) as u16);
    // without -M, as `mmkt count`: FastK's 12 GB, or less if less is free
    crate::count(&inputs, k, table, profile, threads, Some(threads), memory, &prefix, set.contains(&'v'), io)?;
    Ok(ExitCode::SUCCESS)
}

/// FastK lets the extension be left off: try the name, then its suffixes.
fn resolve_input(p: PathBuf) -> anyhow::Result<PathBuf> {
    if p.exists() || p == Path::new("-") {
        return Ok(p);
    }
    for ext in [".cram", ".bam", ".sam", ".fastq", ".fasta", ".fq", ".fa", ".fastq.gz", ".fasta.gz", ".fq.gz", ".fa.gz"] {
        let q = PathBuf::from(format!("{}{ext}", p.display()));
        if q.exists() {
            return Ok(q);
        }
    }
    bail!("Cannot open {} as a .cram|[bs]am|f{{ast}}[aq][.gz]|db|dam file", p.display())
}

/// Histex's `-h` argument: `HIGH` (low = 1) or `LOW:HIGH`.
pub fn parse_hist_range(s: &str) -> anyhow::Result<(u32, u32)> {
    let bad = || anyhow::anyhow!("Syntax of -h option invalid -h[<int(1)>:]<int>");
    // FastK checks the first number whichever form it is (Histex.c)
    let (Some(low), rest) = strtol(s) else { return Err(bad()) };
    if !(1..=0x7fff).contains(&low) {
        bail!("Histogram count {low} is out of range");
    }
    if rest.is_empty() {
        return Ok((1, low as u32));
    }
    let high = match rest.strip_prefix(':').map(strtol) {
        Some((Some(h), "")) => h as i32 as i64, // read into a C int
        _ => return Err(bad()),
    };
    if low > high {
        bail!("Histogram range is invalid");
    }
    Ok((low as u32, high as u32))
}

fn histex(args: &[String]) -> anyhow::Result<ExitCode> {
    let mut set = Vec::new();
    let mut range = None;
    let mut files = Vec::new();
    for a in args {
        if !a.starts_with('-') || a.len() < 2 {
            files.push(a.clone());
        } else if let Some(r) = a.strip_prefix("-h") {
            let (l, h) = parse_hist_range(r)?;
            if r.contains(':') {
                range = Some((l, h));
            } else {
                range = Some((1, h));
            }
        } else {
            flags(a, "kAG1", &mut set)?;
        }
    }
    if set.contains(&'1') {
        bail!("-1 (1-code output) is not supported by mmkt yet");
    }
    if files.len() != 1 {
        eprintln!("Usage: mmkt compat hist [-AGk] [-h[<int(1)>:]<int(100)>] <source>[.hist]\n\n       Histex's command line (see 'mmkt compat --help').");
        return Ok(ExitCode::FAILURE);
    }
    if set.contains(&'G') {
        // Histex's warnings, in its order and number
        if set.contains(&'A') || set.contains(&'k') {
            eprintln!("mmkt: Warning, -G overrides both -A and -k flags");
        }
        if let Some((l, h)) = range {
            if l > 1 {
                eprintln!("mmkt: Warning: -G forces histogram range to a superset of [1,1000]");
            }
            if h < 1000 {
                eprintln!("mmkt: Warning: -G forces histogram range to a superset of [1,1000]");
            }
        }
    }
    let style = if set.contains(&'G') {
        HistStyle::GeneScope
    } else if set.contains(&'A') {
        HistStyle::Ascii
    } else {
        HistStyle::Report
    };
    let h = Histogram::open(&files[0]).map_err(|e| anyhow::anyhow!("Cannot open {} ({})", files[0], cause(&e)))?;
    let opts = HistOptions { range: range.map(|(l, h)| l..=h), instances: set.contains(&'k'), style };
    mmkt::print_hist(&mut std::io::stdout().lock(), &h, &opts)?;
    Ok(ExitCode::SUCCESS)
}

fn tabex(args: &[String]) -> anyhow::Result<ExitCode> {
    let mut set = Vec::new();
    let mut cut = 0u16;
    let mut pos = Vec::new();
    for a in args {
        if !a.starts_with('-') || a.len() < 2 {
            pos.push(a.clone());
        } else if a.starts_with("-t") {
            // counts stop at 32767, so any larger cutoff keeps nothing
            cut = positive(a, "Cutoff for k-mer table")?.min(u16::MAX as i64) as u16;
        } else {
            flags(a, "1AC", &mut set)?;
        }
    }
    if set.contains(&'1') {
        bail!("-1 (1-code output) is not supported by mmkt yet");
    }
    if pos.is_empty() || pos.len() > 2 {
        eprintln!("Usage: mmkt compat table [-AC] [-t<int>] <source>[.ktab] [ <address>[-<address>] ]\n\n       Tabex's command line (see 'mmkt compat --help').");
        return Ok(ExitCode::FAILURE);
    }
    if set.contains(&'C') && (set.contains(&'A') || cut > 0) {
        bail!("-C option incompatible with all other options");
    }
    let style = if set.contains(&'C') {
        TableStyle::Check
    } else if set.contains(&'A') {
        TableStyle::Ascii
    } else {
        TableStyle::Report
    };
    // as the files hold it, as Tabex reads it
    let t = Table::open_as_stored(&pos[0]).map_err(|e| anyhow::anyhow!("Cannot open {} ({})", pos[0], cause(&e)))?;
    print_tabex(&t, pos.get(1).map(|s| s.as_str()), cut, style)?;
    Ok(ExitCode::SUCCESS)
}

/// Prints `table` as Tabex does, `address` being Tabex's optional
/// `<address>[-<address>]` (an address is a 0-based index or a DNA prefix,
/// all the k-mers starting with it), with its messages.
pub fn print_tabex(table: &Table, address: Option<&str>, min_count: u16, style: TableStyle) -> anyhow::Result<()> {
    let mut out = std::io::stdout().lock();
    match tabex_range(table, address)? {
        Some(r) => mmkt::print_table(&mut out, table, r, min_count, style)?,
        // FastK prints this to stdout in every style; with -A that breaks
        // parsers, so there it goes to stderr (a deliberate difference)
        None if style == TableStyle::Ascii => eprint!("\nNothing found in range given !\n"),
        None => {
            write!(out, "\nNothing found in range given !\n")?;
            out.flush()?;
        }
    }
    Ok(())
}

/// The entries Tabex lists for `address` (all if none); `None` where it
/// says "Nothing found" (the two ends meet). An end before the begin (or a
/// negative index) lists nothing, after the header.
fn tabex_range(table: &Table, address: Option<&str>) -> anyhow::Result<Option<std::ops::Range<usize>>> {
    let (b, e) = match address {
        None => (0, table.len() as i64),
        Some(a) => match a.split_once('-') {
            Some((x, y)) => (tabex_address(table, x, true)?, tabex_address(table, y, false)?),
            None => (tabex_address(table, a, true)?, tabex_address(table, a, false)?),
        },
    };
    if b == e {
        return Ok(None);
    }
    Ok(Some(if b > e || b < 0 { 0..0 } else { b as usize..e as usize }))
}

/// One Tabex address as the index of the first entry (`beg`) or one past
/// the last.
fn tabex_address(table: &Table, x: &str, beg: bool) -> anyhow::Result<i64> {
    if let Some((d, rest)) = parse_c_int(x) {
        if !rest.is_empty() {
            bail!("Indx {x} is not an integer");
        }
        if d >= table.len() as i64 {
            bail!("Index {x} is out of bounds");
        }
        return Ok(if beg { d } else { d + 1 });
    }
    if !x.bytes().all(|b| b"acgtACGT".contains(&b)) {
        bail!("String {x} is not dna (acgt)");
    }
    if x.len() > table.k() {
        bail!("String {x} is longer than k-mer size ({})", table.k());
    }
    let r = table.prefix_range(x)?;
    Ok(if beg { r.start } else { r.end } as i64)
}

/// C's `strtol` on a whole word, as Tabex reads an index: optional
/// leading spaces and sign, then digits; the value and what follows.
fn parse_c_int(x: &str) -> Option<(i64, &str)> {
    let t = x.trim_start();
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let digits = b[i..].iter().take_while(|c| c.is_ascii_digit()).count();
    if digits == 0 {
        return None;
    }
    let end = i + digits;
    t[..end].parse::<i64>().ok().map(|v| (v, &t[end..]))
}

/// Profex read arguments: `N`, `N-M` or `N-#`, 1-based; none = all.
pub fn parse_read_ranges(args: &[String], nreads: usize) -> anyhow::Result<Vec<(usize, usize)>> {
    let mut out = Vec::new();
    for a in args {
        let (r1, r2) = match a.split_once('-') {
            Some((x, "#")) => (x.parse::<i64>().ok(), Some(nreads as i64)),
            Some((x, y)) => (x.parse::<i64>().ok(), y.parse::<i64>().ok()),
            None => {
                let x = a.parse::<i64>().ok();
                (x, x)
            }
        };
        let (Some(id1), Some(id2)) = (r1, r2) else {
            bail!("argument '{a}' is not an integer{}", if a.contains('-') { " range" } else { "" });
        };
        if id1 > id2 {
            bail!("range {a} is empty!");
        }
        if id1 <= 0 || id2 > nreads as i64 {
            if id1 == id2 {
                bail!("Id {id1} is out of range [1,{nreads}]");
            }
            bail!("Range {id1}-{id2} is out of range [1,{nreads}]");
        }
        out.push((id1 as usize, id2 as usize));
    }
    Ok(out)
}

fn profex(args: &[String]) -> anyhow::Result<ExitCode> {
    let mut set = Vec::new();
    let mut pos = Vec::new();
    for a in args {
        if !a.starts_with('-') || a.len() < 2 {
            pos.push(a.clone());
        } else {
            flags(a, "1Az", &mut set)?;
        }
    }
    if set.contains(&'1') {
        bail!("-1 (1-code output) is not supported by mmkt yet");
    }
    if pos.is_empty() {
        eprintln!("Usage: mmkt compat prof [-Az] <source_root>[.prof] <read:int>[-(<read:int>|#)] ...\n\n       Profex's command line (see 'mmkt compat --help').");
        return Ok(ExitCode::FAILURE);
    }
    let p = Profiles::open(&pos[0]).map_err(|e| anyhow::anyhow!("Cannot open {} ({})", pos[0], cause(&e)))?;
    let style = if set.contains(&'A') { ProfStyle::Ascii } else { ProfStyle::Report };
    let mut out = std::io::stdout().lock();
    if pos.len() == 1 {
        mmkt::print_profiles(&mut out, &p, 0..p.len(), style, set.contains(&'z'))?;
    }
    // as FastK, each read argument is printed before the next is checked
    for a in &pos[1..] {
        for (first, last) in parse_read_ranges(std::slice::from_ref(a), p.len())? {
            mmkt::print_profiles(&mut out, &p, first - 1..last, style, set.contains(&'z'))?;
        }
    }
    Ok(ExitCode::SUCCESS)
}

/// The range of Logex's `-h`/`-H` (the text after the letter): empty =
/// 1:32767, `N` = 1:N, `L:H`; FastK's checks and messages.
pub fn parse_logex_range(s: &str) -> anyhow::Result<(u32, u32)> {
    // FastK's Logex messages start with a blank line
    let syntax = || anyhow::anyhow!("\nSyntax of -h option invalid -h[<int(1)>:]<int>");
    if s.is_empty() {
        return Ok((1, 0x7fff));
    }
    let (Some(low), rest) = strtol(s) else { return Err(syntax()) };
    if !(1..=0x7fff).contains(&low) {
        bail!("\nHistogram count {low} is out of range");
    }
    if rest.is_empty() {
        return Ok((1, low as u32));
    }
    let high = match rest.strip_prefix(':').map(strtol) {
        Some((Some(h), "")) => h as i32 as i64, // read into a C int, as FastK
        _ => return Err(syntax()),
    };
    if low > high {
        bail!("\nHistogram range is invalid");
    }
    Ok((low as u32, high as u32))
}

/// Runs Logex (`mmkt combine`) on `args` = assignments (`NAME=EXPR`) then tables.
pub fn run_combine(args: &[String], hist: Option<(u32, u32)>, tables: bool, threads: usize) -> anyhow::Result<()> {
    let nass = args.iter().take_while(|a| a.contains('=')).count();
    if nass == 0 {
        bail!("There must be at least one assignment argument");
    }
    let names = &args[nass..];
    if names.is_empty() {
        bail!("There must be at least one table argument");
    }
    if names.len() > mmkt::combine::MAX_TABLES {
        bail!("So sorry, but at most {} tables are possible.", mmkt::combine::MAX_TABLES);
    }
    let ass: Vec<mmkt::combine::Assignment> =
        args[..nass].iter().map(|a| mmkt::combine::Assignment::parse(a, names.len())).collect::<Result<_, _>>()?;
    let tabs: Vec<Table> =
        names.iter().map(|n| Table::open(n).map_err(|e| anyhow::anyhow!("Cannot open table {n} ({})", cause(&e)))).collect::<anyhow::Result<_>>()?;
    tabs.iter().for_each(crate::warn_mended);
    let opts = mmkt::combine::CombineOptions { histogram: hist.map(|(l, h)| l..=h), table: tables, threads };
    mmkt::combine::combine(&ass, &tabs, &opts)?;
    Ok(())
}

fn logex(args: &[String]) -> anyhow::Result<ExitCode> {
    let (mut threads, mut hist, mut tables) = (4usize, None, true);
    let mut pos = Vec::new();
    for a in args {
        if !a.starts_with('-') || a.len() < 2 {
            pos.push(a.clone());
            continue;
        }
        match a.as_bytes()[1] {
            b'h' | b'H' => {
                if a.as_bytes()[1] == b'H' {
                    tables = false;
                }
                hist = Some(parse_logex_range(&a[2..])?);
            }
            b'T' => threads = positive(a, "Number of threads")? as usize,
            _ => flags(a, "", &mut Vec::new())?,
        }
    }
    if pos.is_empty() {
        eprintln!(
            "\nUsage: mmkt compat combine [-T<int(4)>] [-[hH][<int(1)>:]<int(32767)>]\n                           \
             <output:name=expr> ... <source_root>[.ktab] ...\n\n      \
             -T: Use -T threads.\n      -h: Generate histograms.\n      -H: Generate histograms only, no tables.\n\n      \
             Logex's command line (see 'mmkt compat --help'; the expression syntax is in 'mmkt combine --help').\n"
        );
        return Ok(ExitCode::FAILURE);
    }
    run_combine(&pos, hist, tables, threads)?;
    Ok(ExitCode::SUCCESS)
}

/// Runs a merge with Fastmerge's messages for unreadable tables and
/// missing histograms. A source may be given as `X`, `X.ktab` or `X.hist`.
pub fn run_merge(target: &Path, sources: &[PathBuf], opts: &mmkt::merge::MergeOptions) -> anyhow::Result<mmkt::merge::Merged> {
    let mut tables = Vec::with_capacity(sources.len());
    for s in sources {
        let root = s.to_string_lossy();
        let root = root.strip_suffix(".ktab").or_else(|| root.strip_suffix(".hist")).unwrap_or(&root);
        match Table::open(root) {
            Ok(t) => {
                crate::warn_mended(&t);
                tables.push(t)
            }
            Err(e) => bail!("Cannot open table {} ({})", s.display(), cause(&e)),
        }
    }
    let m = mmkt::merge::merge(target, &tables, opts)?;
    if opts.histogram && !m.overflow_exact {
        eprintln!("mmkt: warning: no input histograms => overflow count low");
    }
    Ok(m)
}

/// `-S<n>of<d>`.
fn parse_slice(s: &str) -> anyhow::Result<(usize, usize)> {
    let bad = || anyhow::anyhow!("Syntax of -S option invalid -S<int>of<int>");
    let (n, d) = s.split_once("of").ok_or_else(bad)?;
    let n: i64 = n.parse().map_err(|_| bad())?;
    let d: i64 = d.parse().map_err(|_| bad())?;
    if d < 1 {
        bail!("Fraction denominator {d} is not positive");
    }
    if n < 1 || n > d {
        bail!("Fraction numerator {n} is out of range");
    }
    Ok((n as usize, d as usize))
}

fn fastmerge(args: &[String]) -> anyhow::Result<ExitCode> {
    let mut opts = mmkt::merge::MergeOptions { table: false, histogram: false, ..Default::default() };
    let mut set = Vec::new();
    let mut pos = Vec::new();
    for a in args {
        if !a.starts_with('-') || a.len() < 2 {
            pos.push(a.clone());
            continue;
        }
        let rest = &a[2..];
        match a.as_bytes()[1] {
            b'T' => opts.threads = positive(a, "Number of threads")? as usize,
            b'#' => opts.parts_per_thread = positive(a, "Number of parts per thread")? as usize,
            b'S' => opts.slice = parse_slice(rest)?,
            b'P' => {
                // FastK's cache directory: only checked, mmkt needs none
                if !Path::new(rest).is_dir() {
                    bail!("-P option: cannot open directory {rest}");
                }
            }
            _ => flags(a, "ht", &mut set)?,
        }
    }
    if pos.len() < 3 {
        eprintln!(
            "\nUsage: mmkt compat merge [-ht] [-T<int(4)>] [-#<int(1)>] [-P<dir(/tmp)>] [-S<N:int>of<D:int>]\n                         \
             <target> <source>[.hist|.ktab] ...\n\n      -h: Produce a merged histogram.\n      \
             -t: Produce a merged k-mer table.\n\n      -T: Use -T threads.\n      -#: Produce -# parts per thread.\n      \
             -P: Cache table inputs to this directory (accepted, unused).\n      -S: Divide into D slices and do slice N in [1,D].\n\n      \
             Fastmerge's command line (see 'mmkt compat --help')."
        );
        return Ok(ExitCode::FAILURE);
    }
    opts.histogram = set.contains(&'h');
    opts.table = set.contains(&'t');
    if !opts.histogram && !opts.table {
        bail!("At least one of -h or -t must be set");
    }
    let t = &pos[0];
    if t.len() > 5 && (t.ends_with(".hist") || t.ends_with(".ktab")) {
        bail!("Target name cannot have a .hist, .ktab, or .prof suffix");
    }
    let target = n_prefix(t)?;
    let sources: Vec<PathBuf> = pos[1..].iter().map(PathBuf::from).collect();
    run_merge(&target, &sources, &opts)?;
    Ok(ExitCode::SUCCESS)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prefixes() {
        assert_eq!(default_prefix(Path::new("../BLUE/foo.fastq")), PathBuf::from("../BLUE/foo"));
        assert_eq!(default_prefix(Path::new("x.fa.gz")), PathBuf::from("./x"));
        assert_eq!(default_prefix(Path::new("x.fna")), PathBuf::from("./x"));
        assert_eq!(n_prefix("out/x.y").unwrap(), PathBuf::from("out/x.y"));
        assert!(n_prefix("out/x.ktab").is_err() && n_prefix("out/").is_err());
        let ins = [PathBuf::from("r.fq.gz")];
        assert_eq!(out_prefix(Some(Path::new("o/t.ktab")), &ins).unwrap(), PathBuf::from("o/t"));
        assert_eq!(out_prefix(Some(Path::new("t.x")), &ins).unwrap(), PathBuf::from("t.x"));
        assert_eq!(out_prefix(None, &ins).unwrap(), PathBuf::from("./r"));
        assert!(out_prefix(None, &[PathBuf::from("-")]).is_err());
    }
}
