//! Read counts and assembly copies at every k-mer position of an
//! assembly's sequences, as the comp pass gives them, in pieces.
//!
//! Stand-in: only the items [`organelle`](super::organelle) uses, with the
//! names agreed for the per-window track. The track's own module replaces
//! this file.

/// A position whose k-mer is not one: a base other than a/c/g/t in it.
pub const NO_KMER: u32 = u32::MAX;

/// Consecutive k-mer positions of one sequence: the read count and the
/// assembly's copies of the k-mer starting at each ([`NO_KMER`] for a
/// position with no k-mer). A sequence's pieces come in order.
#[derive(Clone, Copy, Debug)]
pub struct TrackPiece<'a> {
    /// The sequence's ordinal in its file, from 0.
    pub seq: usize,
    /// The sequence's name (its header up to the first space or tab).
    pub name: &'a str,
    /// The sequence's length in bases.
    pub seq_len: usize,
    /// The position of `reads[0]` in the sequence (0-based).
    pub offset: usize,
    /// The read count of the k-mer at each position.
    pub reads: &'a [u32],
    /// The assembly's copies of the k-mer at each position.
    pub asm: &'a [u32],
}
