use anyhow::{Context, Result, ensure};
use std::fs::{File, OpenOptions};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

pub struct Tools {
    directory: Option<PathBuf>,
    cwd: PathBuf,
    log: PathBuf,
}

impl Tools {
    pub fn new(directory: Option<&Path>, cwd: &Path) -> Result<Self> {
        let directory = directory.map(Path::canonicalize).transpose()?;
        Ok(Self {
            directory,
            cwd: cwd.to_owned(),
            log: cwd.join("shovill.log"),
        })
    }

    pub fn command(&self, name: &str) -> Command {
        let requested = Path::new(name);
        let path = if requested.components().count() > 1 {
            requested.to_path_buf()
        } else if let Some(directory) = &self.directory {
            let suffix = std::env::consts::EXE_SUFFIX;
            if name.ends_with(suffix) {
                directory.join(name)
            } else {
                directory.join(format!("{name}{suffix}"))
            }
        } else {
            requested.to_path_buf()
        };
        let mut command = Command::new(path);
        command.current_dir(&self.cwd);
        command
    }

    pub fn check(&self, names: &[&str]) -> Result<()> {
        for name in names {
            let command = self.command(name);
            let path = Path::new(command.get_program());
            let found = if path.components().count() > 1 || self.directory.is_some() {
                let path = self.cwd.join(path);
                executable(&path).then_some(path)
            } else {
                let search = std::env::var_os("PATH").unwrap_or_default();
                std::env::split_paths(&search)
                    .map(|dir| {
                        self.cwd
                            .join(dir)
                            .join(format!("{name}{}", std::env::consts::EXE_SUFFIX))
                    })
                    .find(|path| executable(path))
            };
            let path = found.with_context(|| {
                format!("could not find executable {name}; use PATH or --tools-dir")
            })?;
            println!("{name}  {}", path.display());
        }
        Ok(())
    }

    pub fn log(&self, message: impl std::fmt::Display) -> io::Result<()> {
        eprintln!("[shovill] {message}");
        writeln!(self.log_file()?, "[shovill] {message}")
    }

    pub fn log_file(&self) -> io::Result<File> {
        OpenOptions::new().create(true).append(true).open(&self.log)
    }

    pub fn run(&self, command: &mut Command) -> Result<()> {
        self.log(format_args!("{command:?}"))?;
        let status = command
            .stdout(self.log_file()?)
            .stderr(self.log_file()?)
            .status()
            .with_context(|| format!("could not run {command:?}"))?;
        ensure!(
            status.success(),
            "{command:?} failed with {status}. See {}",
            self.log.display()
        );
        Ok(())
    }

    pub fn output(&self, command: &mut Command) -> Result<Vec<u8>> {
        self.log(format_args!("{command:?}"))?;
        let output = command
            .stdout(Stdio::piped())
            .stderr(self.log_file()?)
            .output()
            .with_context(|| format!("could not run {command:?}"))?;
        self.log_file()?.write_all(&output.stdout)?;
        ensure!(
            output.status.success(),
            "{command:?} failed with {}. See {}",
            output.status,
            self.log.display()
        );
        Ok(output.stdout)
    }
}

fn executable(path: &Path) -> bool {
    path.metadata().is_ok_and(|metadata| {
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            metadata.is_file() && metadata.permissions().mode() & 0o111 != 0
        }
        #[cfg(not(unix))]
        metadata.is_file()
    })
}
