// src/utils/file_chooser.rs
//
// GtkNativeDialog is not a widget and GTK does not keep it alive: the caller
// must hold a reference until it responds. Our choosers are built inside a
// click/action handler and the local goes out of scope as soon as show()
// returns, so on GTK versions that don't hold a ref themselves (4.12 on EL9,
// using the in-process chooser) the dialog is disposed before it ever maps.
// Always show a FileChooserNative through `show` / `show_in`.
//
// In addition, every chooser shown here:
//   - pins CView's launch working directory (cwd, when it is not $HOME or /)
//     as a sidebar shortcut so the folder `cview` was called from is one click
//     away even when the dialog opens in a previously visited folder;
//   - starts in the caller's `start_dir`, else the last folder used in this
//     session, else the launch working directory (when not $HOME or /);
//   - remembers the accepted file's parent directory for later dialogs.

use gtk4::prelude::*;
use gtk4::{FileChooserNative, ResponseType};
use std::cell::RefCell;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

static LAUNCH_DIR: OnceLock<Option<PathBuf>> = OnceLock::new();

thread_local! {
    /// Most recent folder from which the user opened or saved a file in this
    /// CView session.
    static LAST_DIR: RefCell<Option<PathBuf>> = const { RefCell::new(None) };
}

/// Capture the working directory from which CView was launched. Safe to call
/// multiple times; only the first call records `std::env::current_dir()`.
pub fn init_launch_dir() {
    let _ = launch_dir();
}

/// The working directory from which CView was launched, if it exists.
pub fn launch_dir() -> Option<&'static Path> {
    LAUNCH_DIR
        .get_or_init(|| std::env::current_dir().ok().filter(|p| p.is_dir()))
        .as_deref()
}

/// True if `cwd` is a specific working directory worth pinning/defaulting to
/// (i.e. not `$HOME` — already in every file chooser sidebar — and not `/`).
fn is_useful_launch_dir(cwd: &Path, home: Option<&Path>) -> bool {
    if cwd.parent().is_none() {
        return false;
    }
    if let Some(h) = home {
        if cwd == h {
            return false;
        }
        if let (Ok(c1), Ok(c2)) = (cwd.canonicalize(), h.canonicalize()) {
            if c1 == c2 {
                return false;
            }
        }
    }
    true
}

fn useful_launch_dir() -> Option<&'static Path> {
    let cwd = launch_dir()?;
    let home = directories::BaseDirs::new().map(|b| b.home_dir().to_path_buf());
    is_useful_launch_dir(cwd, home.as_deref()).then_some(cwd)
}

/// Remember the parent directory of `path` as the session's last-used folder.
pub fn remember_file(path: &Path) {
    let dir = if path.is_dir() {
        Some(path.to_path_buf())
    } else {
        path.parent().filter(|p| p.is_dir()).map(Path::to_path_buf)
    };
    if let Some(d) = dir {
        LAST_DIR.with(|last| *last.borrow_mut() = Some(d));
    }
}

/// Pick the initial folder for a file chooser: explicit `start_dir` first,
/// else this session's `last_dir`, else `cwd` (when not `$HOME`/`/`).
fn choose_initial_dir(start_dir: Option<&Path>, last_dir: Option<&Path>, cwd: Option<&Path>) -> Option<PathBuf> {
    [start_dir, last_dir, cwd]
        .into_iter()
        .flatten()
        .find(|p| p.is_dir())
        .map(Path::to_path_buf)
}

/// Show `dialog`, keeping it alive until it emits `response` (accept, cancel
/// or close). Connect the caller's own response handler before calling this.
pub fn show(dialog: &FileChooserNative) {
    show_inner(dialog, None, true);
}

/// Like [`show`], starting in `start_dir` when provided (falling back to the
/// session's last-used folder and then CView's launch working directory).
pub fn show_in(dialog: &FileChooserNative, start_dir: Option<&Path>) {
    show_inner(dialog, start_dir, true);
}

/// Like [`show_in`], without updating the session's last-used folder on accept
/// (for config/style pickers such as matplotlib `.mplstyle`).
pub fn show_in_untracked(dialog: &FileChooserNative, start_dir: Option<&Path>) {
    show_inner(dialog, start_dir, false);
}

fn show_inner(dialog: &FileChooserNative, start_dir: Option<&Path>, remember: bool) {
    let cwd = useful_launch_dir();
    if let Some(dir) = cwd {
        // One-click access to the launch directory in the chooser sidebar
        // (honoured by in-process GTK choosers; safely ignored by portals).
        dialog.add_shortcut_folder(&gtk4::gio::File::for_path(dir)).ok();
    }
    let last = LAST_DIR.with(|l| l.borrow().clone());
    if let Some(dir) = choose_initial_dir(start_dir, last.as_deref(), cwd) {
        dialog.set_current_folder(Some(&gtk4::gio::File::for_path(dir))).ok();
    }
    // The handler owns a strong ref to its own dialog — a deliberate cycle,
    // broken on the first response.
    let keep = RefCell::new(Some(dialog.clone()));
    dialog.connect_response(move |d, resp| {
        if remember && resp == ResponseType::Accept {
            if let Some(p) = d.file().and_then(|f| f.path()) {
                remember_file(&p);
            }
        }
        keep.borrow_mut().take();
    });
    dialog.show();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn useful_launch_dir_rejects_home_and_root() {
        let home = Path::new("/home/alice");
        assert!(!is_useful_launch_dir(Path::new("/"), Some(home)));
        assert!(!is_useful_launch_dir(Path::new("/home/alice"), Some(home)));
        assert!(is_useful_launch_dir(Path::new("/home/alice/calc"), Some(home)));
        assert!(is_useful_launch_dir(Path::new("/tmp"), Some(home)));
    }

    #[test]
    fn initial_dir_precedence() {
        let a = std::env::temp_dir();
        let b = std::env::current_dir().unwrap();
        let missing = Path::new("/nonexistent/cview_test_dir_12345");

        // Explicit start_dir wins when it exists.
        assert_eq!(choose_initial_dir(Some(&a), Some(&b), Some(&b)), Some(a.clone()));
        // Missing start_dir falls back to last_dir.
        assert_eq!(choose_initial_dir(Some(missing), Some(&b), Some(&a)), Some(b.clone()));
        // No start_dir and no last_dir falls back to cwd.
        assert_eq!(choose_initial_dir(None, None, Some(&a)), Some(a.clone()));
        // Nothing available -> None (let GTK decide).
        assert_eq!(choose_initial_dir(None, None, None), None);
    }
}
