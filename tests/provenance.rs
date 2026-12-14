//! The provenance line (mm-io's `#mm {json}`): written as the first line of
//! text output that goes to a file, never into a pipe, never by `hist`, and
//! not with --no-provenance or MM_NO_PROVENANCE.

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("provenance").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A table and profiles of two sequences, x.ktab and x.prof, in `d`.
fn setup(d: &Path) {
    std::fs::write(d.join("x.fa"), ">a\nACGTTGCAAGGCTTACGATCGGATCCAGTTAGC\n>b\nTTGACCGATAGGCTAGCATCGATCAGGCATTAC\n").unwrap();
    let ok = cmd(d, &["count", "-k", "11", "-t", "-p", "-T", "1", "x.fa"]).stdout(Stdio::null()).status().unwrap().success();
    assert!(ok);
}

fn cmd(d: &Path, args: &[&str]) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmkt"));
    c.args(args).current_dir(d).env_remove("MM_NO_PROVENANCE").stderr(Stdio::piped());
    c
}

/// Runs mmkt with stdout redirected to the file `out` in `d` (as `> out`), and
/// returns the file.
fn to_file(d: &Path, args: &[&str], out: &str, env_off: bool) -> String {
    let f = std::fs::File::create(d.join(out)).unwrap();
    let mut c = cmd(d, args);
    if env_off {
        c.env("MM_NO_PROVENANCE", "1");
    }
    let o = c.stdout(f).output().unwrap();
    assert!(o.status.success(), "{args:?}: {}", String::from_utf8_lossy(&o.stderr));
    std::fs::read_to_string(d.join(out)).unwrap()
}

/// The record's JSON, if `text` starts with one.
fn record(text: &str) -> Option<&str> {
    text.lines().next().and_then(|l| l.strip_prefix("#mm "))
}

#[test]
fn record_in_files_only() {
    let d = dir("files");
    setup(&d);
    // stdout redirected to a file: the record, then the same text as a pipe gets
    let piped = cmd(&d, &["table", "-A", "x"]).output().unwrap();
    assert!(piped.status.success());
    let piped = String::from_utf8(piped.stdout).unwrap();
    assert!(record(&piped).is_none(), "a pipe got the record");
    let file = to_file(&d, &["table", "-A", "x"], "t.tsv", false);
    let json = record(&file).expect("no record in the file");
    assert!(json.starts_with(r#"{"tool":"mmkt","version":""#), "{json}");
    assert!(json.contains(r#""cmd":["table","-A","x"]"#), "{json}");
    // the input as the file it names, fingerprinted
    assert!(json.contains(r#""inputs":[{"path":"x.ktab","#), "{json}");
    assert!(json.contains(r#""fp":"xxh3:"#), "{json}");
    assert_eq!(&file[file.find('\n').unwrap() + 1..], piped);

    // profiles too; the check of a table prints a verdict, without a record
    assert!(record(&to_file(&d, &["prof", "-A", "x", "1"], "p.tsv", false)).is_some());
    assert!(record(&to_file(&d, &["table", "-C", "x"], "c.txt", false)).is_none());
    // hist never: GenomeScope stops at a '#' line
    for style in [&["hist", "x"][..], &["hist", "-A", "x"], &["hist", "-G", "x"]] {
        assert!(record(&to_file(&d, style, "h.txt", false)).is_none(), "{style:?}");
    }
}

#[test]
fn record_turned_off() {
    let d = dir("off");
    setup(&d);
    let plain = cmd(&d, &["table", "-A", "x"]).output().unwrap().stdout;
    let plain = String::from_utf8(plain).unwrap();
    assert_eq!(to_file(&d, &["table", "-A", "--no-provenance", "x"], "a.tsv", false), plain);
    assert_eq!(to_file(&d, &["table", "-A", "x"], "b.tsv", true), plain);
}

#[test]
fn record_with_output_option() {
    let d = dir("out");
    setup(&d);
    // -o FILE gets the record; stdout to a pipe does not
    let o = cmd(&d, &["windows", "x.fa", "x", "-w", "10", "-o", "w.tsv"]).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let w = std::fs::read_to_string(d.join("w.tsv")).unwrap();
    let json = record(&w).expect("no record with -o");
    // the sequences, then the table
    assert!(json.contains(r#""inputs":[{"path":"x.fa","#) && json.contains(r#"{"path":"x.ktab","#), "{json}");
    let piped = cmd(&d, &["windows", "x.fa", "x", "-w", "10"]).output().unwrap();
    assert_eq!(&w[w.find('\n').unwrap() + 1..], String::from_utf8(piped.stdout).unwrap());
    // count -v puts it in the run log on stderr; nothing goes into FastK's files
    let o = cmd(&d, &["count", "-k", "11", "-v", "-o", "y", "x.fa"]).env_remove("MM_LOG").stdout(Stdio::null()).output().unwrap();
    assert!(o.status.success());
    let e = String::from_utf8(o.stderr).unwrap();
    assert!(e.lines().any(|l| l.starts_with("mmkt [0:00:00] #mm {\"tool\":\"mmkt\"")), "{e}");
}

#[test]
fn record_not_appended_mid_file() {
    let d = dir("append");
    setup(&d);
    std::fs::write(d.join("a.tsv"), "earlier\n").unwrap();
    let f = std::fs::OpenOptions::new().append(true).open(d.join("a.tsv")).unwrap();
    let o = cmd(&d, &["table", "-A", "x"]).stdout(f).output().unwrap();
    assert!(o.status.success());
    let text = std::fs::read_to_string(d.join("a.tsv")).unwrap();
    assert!(text.starts_with("earlier\n") && !text.contains("#mm "), "{text}");
}
