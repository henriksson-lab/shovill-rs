# Upstream Shovill findings

- Format: 1
- Upstream: Shovill 1.4.3, commit 9f0e6c72227309f2c95bc7ce22f804b587e84a0e
- Audited: 2027-01-02, 5 rounds
- Not covered: assembly and polishing algorithms, tool-specific behavior, end-to-end performance, later upstream versions

This review covers argument handling, diagnostics, output files and logs.
The filesystem review had three rounds of fixes and two clean follow-ups.
The findings below apply to the pinned Perl implementation.

### SHOVILL-B001: A downstream logger can mask the command exit status
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: bin/shovill:584–596, run_cmd
- Upstream: found in 9f0e6c722273; latest checked: 9f0e6c722273 (2027-01-02); reported: unknown
- Port: fixed

The shell pipeline returns the status of its final command. A successful
logger can hide a failure earlier in the pipeline. The Rust process runner
redirects output and checks the child status directly.

### SHOVILL-B002: Log failures go unchecked
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: bin/shovill:133–136 and 609–615, msg
- Upstream: found in 9f0e6c722273; latest checked: 9f0e6c722273 (2027-01-02); reported: unknown
- Port: partial

The Perl script does not check the initial log copy or the open, write
and close results for individual log entries. Rust propagates open and
write errors from its own logger. It cannot guarantee that subprocesses
detect errors writing to their redirected descriptors.

### SHOVILL-B003: An unsuccessful directory change leaves relative paths in the wrong directory
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: bin/shovill:129–135, top-level chdir
- Upstream: found in 9f0e6c722273; latest checked: 9f0e6c722273 (2027-01-02); reported: unknown
- Port: fixed

Failure to enter the output directory does not stop execution. The next
relative log path can refer to the caller's directory. The Rust CLI uses
explicit paths and checks failures when starting a child in its working directory.

### SHOVILL-B004: Unchecked final file moves can lose a requested output
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: bin/shovill:358–362 and 415, move calls
- Upstream: found in 9f0e6c722273; latest checked: 9f0e6c722273 (2027-01-02); reported: unknown
- Port: fixed

The script ignores the return values of several moves, so an unsuccessful
move can go unreported. The Rust output writer returns errors from staging,
syncing and installing each file. A later failure does not roll back earlier
files.
