//! The run log on stderr (mm-io's `mmio::log`): a start line, steps and a
//! summary; `-q`, `-v`, `MM_LOG` and `--log FILE`; failures and warnings;
//! and none for `mmkt compat`, which keeps FastK's quiet stderr.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mmkt-runlog-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn mmkt(d: &Path, args: &[&str], env: &[(&str, &str)]) -> Output {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmkt"));
    c.args(args).current_dir(d);
    for v in ["MM_LOG", "MM_PROGRESS", "MM_PROGRESS_EVERY", "MM_NO_PROVENANCE"] {
        c.env_remove(v);
    }
    c.envs(env.iter().copied()).output().unwrap()
}

fn text(b: &[u8]) -> String {
    String::from_utf8(b.to_vec()).unwrap()
}

#[test]
fn run_log() {
    let d = dir("log");
    // 400 reads of 100 bases from a 5 kb sequence
    let mut seed = 5u64;
    let mut rnd = |n: u64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 33) % n
    };
    let g: Vec<u8> = (0..5000).map(|_| b"ACGT"[rnd(4) as usize]).collect();
    let mut fa = Vec::new();
    for i in 0..400 {
        let at = rnd(4900) as usize;
        fa.extend_from_slice(format!(">r{i}\n").as_bytes());
        fa.extend_from_slice(&g[at..at + 100]);
        fa.push(b'\n');
    }
    std::fs::write(d.join("r.fa"), fa).unwrap();

    // by default: the start line, the steps and the summary
    let o = mmkt(&d, &["count", "-k", "21", "-t", "-T", "2", "r.fa"], &[]);
    let e = text(&o.stderr);
    assert!(o.status.success(), "{e}");
    let lines: Vec<&str> = e.lines().collect();
    let start = format!("mmkt {} count · started ", env!("CARGO_PKG_VERSION"));
    assert!(lines[0].starts_with(&start) && lines[0].contains(" UTC · 2 threads · r.fa ("), "{e}");
    assert!(lines.contains(&"mmkt [0:00:00] counting 21-mers"), "{e}");
    assert!(lines.iter().any(|l| l.contains(" instances: wrote ") && l.ends_with("r.hist, ./r.ktab")), "{e}");
    assert!(lines.last().unwrap().starts_with("mmkt done in ") && e.contains(" · peak memory "), "{e}");
    // details only with -v
    assert!(!e.contains("--mem"), "{e}");

    // -q: nothing for a run that works; MM_LOG=quiet the same, but a flag wins
    let o = mmkt(&d, &["count", "-q", "-k", "21", "-o", "q", "r.fa"], &[]);
    assert!(o.status.success() && o.stderr.is_empty(), "{}", text(&o.stderr));
    let o = mmkt(&d, &["hist", "r"], &[("MM_LOG", "quiet")]);
    assert!(o.status.success() && o.stderr.is_empty() && !o.stdout.is_empty(), "{}", text(&o.stderr));
    let o = mmkt(&d, &["hist", "-v", "r"], &[("MM_LOG", "quiet")]);
    assert!(text(&o.stderr).contains("mmkt done in "), "{}", text(&o.stderr));
    // and the data on stdout is the same whatever the level
    assert_eq!(o.stdout, mmkt(&d, &["hist", "r"], &[]).stdout);

    // -v: details, such as the settings and the provenance line (which
    // FastK's binary files have no room for)
    let o = mmkt(&d, &["count", "-v", "-k", "21", "-o", "v", "r.fa"], &[]);
    let e = text(&o.stderr);
    assert!(e.contains("] --mem ") && e.contains("] #mm {\"tool\":\"mmkt\""), "{e}");

    // --log FILE: the provenance record, then everything at the debug
    // level with clock times, whatever the level on stderr
    let o = mmkt(&d, &["count", "-q", "-k", "21", "--log", "run.log", "-o", "l", "r.fa"], &[]);
    assert!(o.status.success() && o.stderr.is_empty(), "{}", text(&o.stderr));
    let log = std::fs::read_to_string(d.join("run.log")).unwrap();
    let lines: Vec<&str> = log.lines().collect();
    assert!(lines[0].starts_with("#mm {\"tool\":\"mmkt\""), "{log}");
    assert!(lines[1].contains(" [0:00:00] mmkt ") && lines[1].contains(" count · started "), "{log}");
    assert!(log.contains("] --mem ") && log.contains("] counting 21-mers"), "{log}");
    // reading: the input's bytes, its size on disk
    assert!(log.contains("] reading done: "), "{log}");
    assert!(lines.last().unwrap().contains("] mmkt done in "), "{log}");
    // ... and without the record under --no-provenance
    let o = mmkt(&d, &["hist", "--peaks", "--log", "run2.log", "r"], &[]);
    assert!(o.status.success());
    let log = std::fs::read_to_string(d.join("run2.log")).unwrap();
    assert!(log.starts_with("#mm {\"tool\":\"mmkt\""), "{log}");
    let o = mmkt(&d, &["table", "--no-provenance", "--log", "run3.log", "r"], &[]);
    assert!(o.status.success());
    assert!(!std::fs::read_to_string(d.join("run3.log")).unwrap().contains("#mm"));

    // a failure: the summary says so, then the error, even with -q; exit 1
    let o = mmkt(&d, &["table", "-q", "nothere"], &[]);
    let e = text(&o.stderr);
    assert_eq!(o.status.code(), Some(1), "{e}");
    let lines: Vec<&str> = e.lines().collect();
    assert!(lines[0].starts_with("mmkt failed after "), "{e}");
    assert!(lines[1].starts_with("mmkt: error: ") && lines[1].contains("nothere.ktab"), "{e}");

    // warnings keep their words
    assert!(mmkt(&d, &["count", "-q", "-k", "21", "-t=2", "-o", "r2", "r.fa"], &[]).status.success());
    let o = mmkt(&d, &["shared", "r", "r2"], &[]);
    let e = text(&o.stderr);
    assert!(o.status.success() && e.contains("\nmmkt: warning: table r2 leaves out k-mers with counts below 2"), "{e}");

    // a --log FILE that is an input is refused, not emptied (mm-io 0.2.1)
    let before = std::fs::read(d.join("r.fa")).unwrap();
    let o = mmkt(&d, &["count", "-k", "21", "--log", "r.fa", "-o", "x", "r.fa"], &[]);
    assert!(!o.status.success() && text(&o.stderr).contains("is also an input"), "{}", text(&o.stderr));
    assert_eq!(std::fs::read(d.join("r.fa")).unwrap(), before);

    // mmkt compat keeps FastK's quiet stderr
    let o = mmkt(&d, &["compat", "hist", "-h1:3", "r.hist"], &[]);
    assert!(o.status.success() && o.stderr.is_empty() && !o.stdout.is_empty(), "{}", text(&o.stderr));
    std::fs::remove_dir_all(&d).unwrap();
}
