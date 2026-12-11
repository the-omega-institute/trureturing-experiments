use std::ffi::OsString;
use std::fs::{File, OpenOptions};
use std::io::{self, Write};
use std::os::unix::fs::OpenOptionsExt;
use std::path::Path;

pub(crate) fn persist(path: &Path, data: &[u8]) -> io::Result<()> {
    replace_and_sync(
        path,
        data,
        |a, b| std::fs::rename(a, b),
        |p| File::open(p)?.sync_all(),
    )
}

fn replace_and_sync(
    path: &Path,
    data: &[u8],
    replace: impl FnOnce(&Path, &Path) -> io::Result<()>,
    sync_parent: impl FnOnce(&Path) -> io::Result<()>,
) -> io::Result<()> {
    let name = path
        .file_name()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing file name"))?;
    let mut temp = OsString::from(name);
    temp.push(".tmp");
    let temporary = path.with_file_name(temp);
    let mut stream = OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(true)
        .mode(0o600)
        .custom_flags(libc::O_NOFOLLOW)
        .open(&temporary)?;
    stream.write_all(data)?;
    stream.flush()?;
    stream.sync_all()?;
    drop(stream);
    replace(&temporary, path)?;
    sync_parent(
        path.parent().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "missing parent directory")
        })?,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    #[test]
    fn failure_preserves_the_authors_visibility_contract() {
        let dir = std::env::temp_dir().join(format!("xi-publication-{}-sync", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let file = dir.join("report.md");
        fs::write(&file, b"earlier").unwrap();
        assert!(
            replace_and_sync(
                &file,
                b"new",
                |_, _| Err(io::Error::other("before replacement")),
                |_| Ok(())
            )
            .is_err()
        );
        assert_eq!(fs::read(&file).unwrap(), b"earlier");
        assert!(
            replace_and_sync(
                &file,
                b"new",
                |a, b| fs::rename(a, b),
                |_| Err(io::Error::other("after replacement"))
            )
            .is_err()
        );
        assert_eq!(fs::read(&file).unwrap(), b"new");
        let old = dir.join("immutable");
        fs::write(&old, b"do not replace").unwrap();
        std::os::unix::fs::symlink(&old, dir.join("report.md.tmp")).unwrap();
        assert!(persist(&file, b"third").is_err());
        assert_eq!(fs::read(&old).unwrap(), b"do not replace");
        fs::remove_dir_all(dir).unwrap();
    }
}
