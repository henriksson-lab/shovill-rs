#![cfg(feature = "cli")]

use std::process::Command;

#[test]
fn usage_errors_and_help_have_distinct_status() {
    let help = Command::new(env!("CARGO_BIN_EXE_shovill-rs"))
        .arg("--help")
        .output()
        .unwrap();
    assert!(help.status.success());
    assert!(!help.stdout.is_empty());
    let usage = Command::new(env!("CARGO_BIN_EXE_shovill-rs"))
        .arg("--invalid-option")
        .output()
        .unwrap();
    assert_eq!(usage.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&usage.stderr).contains("--invalid-option"));
}

#[test]
#[cfg(target_os = "linux")]
fn help_write_failure_is_reported() -> std::io::Result<()> {
    let full = std::fs::OpenOptions::new().write(true).open("/dev/full")?;
    let out = Command::new(env!("CARGO_BIN_EXE_shovill-rs"))
        .arg("--help")
        .stdout(full)
        .output()?;
    assert_eq!(out.status.code(), Some(1));
    assert!(!String::from_utf8_lossy(&out.stderr).contains("panicked"));
    Ok(())
}
