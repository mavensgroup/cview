// src/rendering/fonts.rs
//
// The fonts matplotlib brings with it. Its styles name DejaVu Sans or Serif,
// which are rare on Windows and macOS and not on every Linux; without them a
// figure would be set in another font than matplotlib's. CView carries the
// same files (assets/fonts, from matplotlib, with their licence) and loads
// them when the system lacks the family. They are not installed: only CView
// sees them.

use std::path::{Path, PathBuf};

/// (family, file name, font).
const FONTS: [(&str, &str, &[u8]); 4] = [
    ("DejaVu Sans", "DejaVuSans.ttf", include_bytes!("../../assets/fonts/DejaVuSans.ttf")),
    ("DejaVu Sans", "DejaVuSans-Oblique.ttf", include_bytes!("../../assets/fonts/DejaVuSans-Oblique.ttf")),
    ("DejaVu Serif", "DejaVuSerif.ttf", include_bytes!("../../assets/fonts/DejaVuSerif.ttf")),
    ("DejaVu Serif", "DejaVuSerif-Italic.ttf", include_bytes!("../../assets/fonts/DejaVuSerif-Italic.ttf")),
];

/// Load what the system lacks, for the calling thread's text (once). Returns
/// what went wrong, if anything: figures are then drawn in the next font of
/// the style.
pub fn ensure() -> Option<String> {
    thread_local! {
        static DONE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }
    if DONE.with(|d| d.replace(true)) {
        return None;
    }
    let have = super::mpl_style::installed_families();
    let missing: Vec<_> = FONTS.iter().filter(|f| !have.iter().any(|h| h.eq_ignore_ascii_case(f.0))).collect();
    if missing.is_empty() {
        return None;
    }
    let dir = directories::ProjectDirs::from("com", "example", "cview").map(|p| p.cache_dir().join("fonts")).unwrap_or_else(|| std::env::temp_dir().join("cview-fonts"));
    let load = || -> Result<(), String> {
        for (_, name, data) in missing {
            let file = unpack(&dir, name, data)?;
            add(&file)?;
        }
        Ok(())
    };
    let result = load();
    refresh();
    result.err().map(|e| format!("could not load matplotlib's DejaVu fonts: {e}"))
}

/// Write a font to `dir`, unless it is there already.
fn unpack(dir: &Path, name: &str, data: &[u8]) -> Result<PathBuf, String> {
    let file = dir.join(name);
    if std::fs::metadata(&file).is_ok_and(|m| m.len() == data.len() as u64) {
        return Ok(file);
    }
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    std::fs::write(&file, data).map_err(|e| format!("{}: {e}", file.display()))?;
    Ok(file)
}

#[cfg(not(target_os = "macos"))]
fn c_path(file: &Path) -> Result<std::ffi::CString, String> {
    std::ffi::CString::new(file.to_string_lossy().as_bytes()).map_err(|e| e.to_string())
}

/// Linux: tell fontconfig, whose fonts Pango lists. (Pango's own call needs
/// a newer Pango than EL9 has.)
#[cfg(target_os = "linux")]
fn add(file: &Path) -> Result<(), String> {
    #[link(name = "fontconfig")]
    extern "C" {
        fn FcConfigAppFontAddFile(config: *mut std::ffi::c_void, file: *const std::ffi::c_uchar) -> std::ffi::c_int;
    }
    let path = c_path(file)?;
    // SAFETY: a null config is the current one, which fontconfig makes at
    // need; the path is a live C string that is copied.
    let ok = unsafe { FcConfigAppFontAddFile(std::ptr::null_mut(), path.as_ptr().cast()) };
    if ok != 0 { Ok(()) } else { Err(format!("fontconfig refused {}", file.display())) }
}

/// macOS: tell CoreText, whose fonts Pango lists there, for this process only.
/// (Pango's own call is not implemented for CoreText.)
#[cfg(target_os = "macos")]
fn add(file: &Path) -> Result<(), String> {
    use std::ffi::{c_void, OsStr};
    use std::os::unix::ffi::OsStrExt;
    #[cfg_attr(target_os = "macos", link(name = "CoreFoundation", kind = "framework"))]
    extern "C" {
        fn CFURLCreateFromFileSystemRepresentation(allocator: *const c_void, path: *const u8, length: isize, directory: u8) -> *const c_void;
        fn CFErrorGetCode(error: *const c_void) -> isize;
        fn CFRelease(object: *const c_void);
    }
    #[cfg_attr(target_os = "macos", link(name = "CoreText", kind = "framework"))]
    extern "C" {
        fn CTFontManagerRegisterFontsForURL(url: *const c_void, scope: u32, error: *mut *const c_void) -> bool;
    }
    /// kCTFontManagerScopeProcess.
    const PROCESS: u32 = 1;
    /// This file, or a font of its name, is registered already.
    const THERE: [isize; 2] = [105, 305];
    let path: &OsStr = file.as_os_str();
    let bytes = path.as_bytes();
    let refused = |why: String| Err(format!("CoreText refused {}{why}", file.display()));
    // SAFETY: the bytes live through the call, which copies them; the objects
    // made here are released once.
    unsafe {
        let url = CFURLCreateFromFileSystemRepresentation(std::ptr::null(), bytes.as_ptr(), bytes.len() as isize, 0);
        if url.is_null() {
            return refused(String::new());
        }
        let mut error = std::ptr::null();
        let ok = CTFontManagerRegisterFontsForURL(url, PROCESS, &mut error);
        CFRelease(url);
        let code = if error.is_null() { 0 } else { CFErrorGetCode(error) };
        if !error.is_null() {
            CFRelease(error);
        }
        if ok || THERE.contains(&code) { Ok(()) } else { refused(format!(" (error {code})")) }
    }
}

/// A new font map, which reads the list of fonts again.
#[cfg(any(target_os = "linux", target_os = "macos"))]
fn refresh() {
    pangocairo::FontMap::set_default(None::<&pangocairo::FontMap>);
}

/// Windows, where CView brings its own Pango (1.56 or later).
#[cfg(not(any(target_os = "linux", target_os = "macos")))]
fn add(file: &Path) -> Result<(), String> {
    use gtk4::glib::{self, translate::ToGlibPtr};
    use gtk4::pango;
    use gtk4::prelude::Cast;
    extern "C" {
        fn pango_font_map_add_font_file(
            map: *mut pango::ffi::PangoFontMap,
            file: *const std::ffi::c_char,
            error: *mut *mut glib::ffi::GError,
        ) -> glib::ffi::gboolean;
    }
    let path = c_path(file)?;
    let map = pangocairo::FontMap::default().upcast::<pango::FontMap>();
    let mut error = std::ptr::null_mut();
    // SAFETY: the map is alive for the call, the path a live C string that is
    // copied; an error is freed below.
    let ok = unsafe { pango_font_map_add_font_file(map.to_glib_none().0, path.as_ptr(), &mut error) };
    if !error.is_null() {
        // SAFETY: Pango made it for us.
        unsafe { glib::ffi::g_error_free(error) };
    }
    if ok != 0 { Ok(()) } else { Err(format!("Pango refused {}", file.display())) }
}

#[cfg(not(any(target_os = "linux", target_os = "macos")))]
fn refresh() {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matplotlibs_fonts_are_there_on_every_system() {
        assert_eq!(ensure(), None);
        let have = crate::rendering::mpl_style::installed_families();
        for f in ["DejaVu Sans", "DejaVu Serif"] {
            assert!(have.iter().any(|h| h == f), "{f} is not among {} families", have.len());
        }
    }

    #[test]
    fn the_files_load_by_themselves() {
        // Not removed: once loaded, any test's text may be drawn from them.
        let dir = std::env::temp_dir().join("cview-test-fonts");
        for (_, name, data) in FONTS {
            add(&unpack(&dir, name, data).unwrap()).unwrap();
        }
        assert!(add(&dir.join("none.ttf")).is_err());
    }
}
