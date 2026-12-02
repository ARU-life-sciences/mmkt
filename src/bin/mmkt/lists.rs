//! The small TSV files the commands that compare tables take: `--tables`
//! (shared, windows, enrich matrix), `--pairs` and `--norm` (enrich).
//! Command-line formats, so they live here rather than in the library.

use std::path::{Path, PathBuf};

use anyhow::bail;

/// One line of a `--tables` TSV: `path`, `name<TAB>path` or
/// `name<TAB>path<TAB>normaliser` (`#` comments and blank lines skipped).
/// Without a name, the table goes by its file name without `.ktab`.
#[derive(Debug, PartialEq)]
pub struct Listed {
    pub name: Option<String>,
    pub path: PathBuf,
    pub norm: Option<f64>,
}

fn read(path: &Path) -> anyhow::Result<String> {
    std::fs::read_to_string(path).map_err(|e| anyhow::anyhow!("{}: {e}", path.display()))
}

/// Reads a `--tables` TSV.
pub fn read_table_list(path: &Path) -> anyhow::Result<Vec<Listed>> {
    let mut out = Vec::new();
    for (i, line) in read(path)?.lines().enumerate() {
        let line = line.trim_end();
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').map(str::trim).collect();
        let at = || format!("{}:{}", path.display(), i + 1);
        out.push(match f.len() {
            1 => Listed { name: None, path: PathBuf::from(f[0]), norm: None },
            2 => Listed { name: Some(f[0].to_string()), path: PathBuf::from(f[1]), norm: None },
            3 => {
                let v: f64 = f[2].parse().map_err(|_| anyhow::anyhow!("{}: {:?} is not a number", at(), f[2]))?;
                Listed { name: Some(f[0].to_string()), path: PathBuf::from(f[1]), norm: Some(v) }
            }
            _ => bail!("{}: expected path, name<TAB>path or name<TAB>path<TAB>normaliser", at()),
        });
    }
    Ok(out)
}

/// Reads a `--norm` TSV: `table<TAB>normaliser` per line.
pub fn read_norms(path: &Path) -> anyhow::Result<Vec<(String, f64)>> {
    let mut out = Vec::new();
    for (i, line) in read(path)?.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut f = line.split('\t');
        let (Some(name), Some(v)) = (f.next(), f.next()) else {
            bail!("{}:{}: expected table<TAB>normaliser", path.display(), i + 1);
        };
        let v: f64 = v.trim().parse().map_err(|_| anyhow::anyhow!("{}:{}: {v:?} is not a number", path.display(), i + 1))?;
        out.push((name.trim().to_string(), v));
    }
    Ok(out)
}

/// Reads a `--pairs` TSV: per line, the names of a group of homeologs
/// (two or more, whitespace-separated), as indices into `names`.
pub fn read_groups(path: &Path, names: &[&str]) -> anyhow::Result<Vec<Vec<usize>>> {
    let mut out = Vec::new();
    for (i, line) in read(path)?.lines().enumerate() {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let g = line
            .split_whitespace()
            .map(|n| {
                names.iter().position(|m| *m == n).ok_or_else(|| {
                    anyhow::anyhow!("{}:{}: no table named {n} (tables: {})", path.display(), i + 1, names.join(", "))
                })
            })
            .collect::<anyhow::Result<Vec<_>>>()?;
        if g.len() < 2 {
            bail!("{}:{}: a group needs at least two tables", path.display(), i + 1);
        }
        out.push(g);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn files() {
        let dir = std::env::temp_dir().join(format!("mmkt-lists-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("tables.tsv"), "# name, path, normaliser\nkmers/chr1.ktab\nB\tkmers/chr2\nC\tkmers/chr3\t5e7\n").unwrap();
        let t = read_table_list(&dir.join("tables.tsv")).unwrap();
        assert_eq!(t[0], Listed { name: None, path: "kmers/chr1.ktab".into(), norm: None });
        assert_eq!(t[2], Listed { name: Some("C".into()), path: "kmers/chr3".into(), norm: Some(5e7) });

        std::fs::write(dir.join("pairs.tsv"), "chr1\tB\tC\n").unwrap();
        assert_eq!(read_groups(&dir.join("pairs.tsv"), &["chr1", "B", "C"]).unwrap(), [vec![0, 1, 2]]);
        assert!(read_groups(&dir.join("pairs.tsv"), &["chr1", "B"]).is_err());

        std::fs::write(dir.join("norms.tsv"), "chr1\t4.1e7\nB\t3.9e7\n").unwrap();
        assert_eq!(read_norms(&dir.join("norms.tsv")).unwrap(), [("chr1".to_string(), 4.1e7), ("B".to_string(), 3.9e7)]);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
