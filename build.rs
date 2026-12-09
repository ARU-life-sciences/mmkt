// The git commit for the CLI's provenance line (mm-io), as MMIO_GIT.
fn main() {
    #[cfg(feature = "cli")]
    mmio::build::emit_git();
}
