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

/// A new font map, which reads the list of fonts again.
#[cfg(target_os = "linux")]
fn refresh() {
    pangocairo::FontMap::set_default(None::<&pangocairo::FontMap>);
}

/// Windows and macOS, where CView brings its own Pango (1.56 or later).
#[cfg(not(target_os = "linux"))]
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

#[cfg(not(target_os = "linux"))]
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
