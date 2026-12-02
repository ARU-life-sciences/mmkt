use std::path::PathBuf;

/// Everything that can go wrong in mmkt, with the file or value at fault.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// A k-mer length this build cannot use.
    #[error("k = {k} is not supported: k must be in {min}..={max}")]
    BadK { k: usize, min: usize, max: usize },

    /// A string that should be DNA has a letter other than a, c, g or t.
    #[error("'{0}' is not DNA (a, c, g, t only)")]
    NotDna(String),

    /// An operating-system error on a file.
    #[error("{}: {source}", path.display())]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    /// A sequence file that could not be read or parsed.
    #[error("reading {}: {source:#}", path.display())]
    Input { path: PathBuf, source: anyhow::Error },

    /// A k-mer file (histogram, table, profile) that is not what it should be.
    #[error("{}: {msg}", path.display())]
    Format { path: PathBuf, msg: String },

    /// An argument or combination of options that cannot work.
    #[error("{0}")]
    Invalid(String),
}

/// `Result` with mmkt's [`Error`].
pub type Result<T, E = Error> = std::result::Result<T, E>;

impl Error {
    pub(crate) fn io(path: impl Into<PathBuf>, source: std::io::Error) -> Error {
        Error::Io { path: path.into(), source }
    }

    pub(crate) fn format(path: impl Into<PathBuf>, msg: impl Into<String>) -> Error {
        Error::Format { path: path.into(), msg: msg.into() }
    }
}

/// Adds the path to an `io::Result`.
pub(crate) trait IoContext<T> {
    fn at(self, path: &std::path::Path) -> Result<T>;
}

impl<T> IoContext<T> for std::io::Result<T> {
    fn at(self, path: &std::path::Path) -> Result<T> {
        self.map_err(|e| Error::io(path, e))
    }
}
