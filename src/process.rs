use anyhow::{Context, Result, ensure};
use std::fs::{File, OpenOptions};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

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
            writeln!(io::stdout().lock(), "{name}  {}", path.display())?;
        }
        Ok(())
    }

    pub fn log(&self, message: impl std::fmt::Display) -> io::Result<()> {
        writeln!(io::stderr().lock(), "[shovill] {message}")?;
        writeln!(self.log_file()?, "[shovill] {message}")
    }

    pub fn validate_log(&self, inputs: &[PathBuf]) -> Result<()> {
        if let Some(meta) = self.log_metadata()? {
            protect_inputs(&self.log, &meta, inputs)?;
        }
        Ok(())
    }

    fn log_metadata(&self) -> io::Result<Option<std::fs::Metadata>> {
        match self.log.symlink_metadata() {
            Ok(meta) if !meta.is_file() || meta.permissions().readonly() => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "log must be a writable regular file: {}",
                    self.log.display()
                ),
            )),
            Ok(meta) => Ok(Some(meta)),
            Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
            Err(e) => Err(e),
        }
    }

    pub fn log_file(&self) -> io::Result<File> {
        let before = self.log_metadata()?;
        let file = OpenOptions::new()
            .append(true)
            .create_new(before.is_none())
            .open(&self.log)?;
        let opened = file.metadata()?;
        if !opened.is_file() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "log is not a regular file",
            ));
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if opened.nlink() != 1 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "refusing to append to a multiply linked log",
                ));
            }
            if before.is_some_and(|meta| (meta.dev(), meta.ino()) != (opened.dev(), opened.ino())) {
                return Err(io::Error::other("log changed while opening"));
            }
        }
        Ok(file)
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

/// Compare file identities, including hard links and alternate mount paths.
/// Unix metadata avoids opening named pipes and write-only files for reading.
pub(crate) fn protect_inputs(
    destination: &Path,
    meta: &std::fs::Metadata,
    inputs: &[PathBuf],
) -> Result<()> {
    for input in inputs {
        #[cfg(unix)]
        let same = {
            use std::os::unix::fs::MetadataExt;
            let source = input
                .metadata()
                .with_context(|| format!("checking input {}", input.display()))?;
            (source.dev(), source.ino()) == (meta.dev(), meta.ino())
        };
        #[cfg(not(unix))]
        let same = {
            let _ = meta;
            same_file::is_same_file(input, destination)?
        };
        ensure!(
            !same,
            "output {} would overwrite input {}",
            destination.display(),
            input.display()
        );
    }
    Ok(())
}
