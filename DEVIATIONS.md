# Shovill compatibility notes

- Format: 1
- Upstream: Shovill 1.4.3, commit 9f0e6c72227309f2c95bc7ce22f804b587e84a0e
- Audited: 2027-01-02, 5 rounds
- Not covered: assembly and polishing algorithms, tool-specific behavior, end-to-end performance, later upstream versions

### SHOVILL-D001: Output replacement
- Reason: safety
- Output: none
- Upstream: writes and moves files inside the output directory
- Here: stages each final file, checks the destination and syncs the file before replacement

The output directory is not locked. Concurrent writers can still interfere
with each other. The containing directory is not synced after the rename.

### SHOVILL-D002: Command-line interface
- Reason: api
- Output: formatting
- Upstream: a single Perl program
- Here: a feature-gated Rust CLI with subcommands, clap diagnostics and a compatibility entry point

### SHOVILL-D003: Temporary files
- Reason: safety
- Output: none
- Upstream: changes the process working directory and uses a temporary directory
- Here: specifies working directories explicitly and uses a separate directory for each disk-backed run
