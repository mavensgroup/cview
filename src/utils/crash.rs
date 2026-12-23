//! A record of the last crash.
//!
//! A panic inside a GTK callback cannot unwind into C, so it ends the app.
//! On Windows the release build has no console, so the message is lost and
//! the window simply disappears. The panic hook runs before the app ends: it
//! writes the message, where in the code it happened and a backtrace to
//! `crash.log` beside the settings, and leaves a flag file. The next start
//! sees the flag and tells the user in the System Log where the record is.
//!
//! A panic that was caught (a worker job, see `utils::task`) is recorded too,
//! but the app goes on and, at a normal exit, removes the flag, so only a
//! real crash is reported at the next start. Crashes that are not panics
//! (an access violation, the GPU driver, running out of stack) leave no
//! record here.

use std::io::Write;
use std::path::PathBuf;
use std::sync::Mutex;

/// Keep one crash record of reasonable size: older ones are dropped.
const MAX_BYTES: u64 = 256 * 1024;

static WRITING: Mutex<()> = Mutex::new(());

fn dir() -> Option<PathBuf> {
    // The same folder as settings.json (`Config::get_path`).
    directories::ProjectDirs::from("com", "example", "cview").map(|p| p.config_dir().to_path_buf())
}

/// Where the record is written.
pub fn log_path() -> Option<PathBuf> {
    dir().map(|d| d.join("crash.log"))
}

fn flag_path() -> Option<PathBuf> {
    dir().map(|d| d.join("crash.pending"))
}

/// The text written for one panic.
fn record(info: &std::panic::PanicHookInfo<'_>, backtrace: &std::backtrace::Backtrace) -> String {
    let message = info
        .payload()
        .downcast_ref::<&str>()
        .map(|s| s.to_string())
        .or_else(|| info.payload().downcast_ref::<String>().cloned())
        .unwrap_or_else(|| "(no message)".into());
    let place = info.location().map_or_else(|| "unknown place".into(), |l| format!("{}:{}", l.file(), l.line()));
    let when = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let thread = std::thread::current().name().unwrap_or("unnamed").to_string();
    format!(
        "==== CView {} on {} ({}), unix time {when}\n\
         panic in thread '{thread}' at {place}:\n{message}\n\nbacktrace:\n{backtrace}\n\n",
        env!("CARGO_PKG_VERSION"),
        std::env::consts::OS,
        std::env::consts::ARCH,
    )
}

fn write(text: &str) -> std::io::Result<()> {
    let (Some(log), Some(flag)) = (log_path(), flag_path()) else { return Ok(()) };
    if let Some(d) = log.parent() {
        std::fs::create_dir_all(d)?;
    }
    let _guard = WRITING.lock().unwrap_or_else(|e| e.into_inner());
    let too_big = std::fs::metadata(&log).is_ok_and(|m| m.len() > MAX_BYTES);
    let mut f = std::fs::OpenOptions::new()
        .create(true)
        .append(!too_big)
        .write(true)
        .truncate(too_big)
        .open(&log)?;
    f.write_all(text.as_bytes())?;
    std::fs::write(flag, b"")
}

/// Record every panic, then report it as before (stderr, where there is one).
pub fn install() {
    let default = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let backtrace = std::backtrace::Backtrace::force_capture();
        // Never panic inside the hook: a failed write is only lost.
        let _ = write(&record(info, &backtrace));
        default(info);
    }));
}

/// If the last run crashed, say so in the System Log, once. Call after
/// `console::init`.
pub fn report_last() {
    let (Some(log), Some(flag)) = (log_path(), flag_path()) else { return };
    if flag.exists() {
        let _ = std::fs::remove_file(&flag);
        crate::utils::console::log_warn(&format!(
            "CView closed unexpectedly the last time it ran. What happened was saved in {}: \
             please send that file with your report.",
            log.display()
        ));
    }
}

/// At a normal exit: any panic recorded in this run was caught, not a crash.
pub fn clear_pending() {
    if let Some(flag) = flag_path() {
        let _ = std::fs::remove_file(flag);
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_record_names_the_message_the_place_and_the_version() {
        let seen = std::sync::Arc::new(std::sync::Mutex::new(String::new()));
        let s = seen.clone();
        // Other tests panic on purpose at the same time: keep only this one.
        let me = std::thread::current().id();
        let old = std::panic::take_hook();
        std::panic::set_hook(Box::new(move |info| {
            if std::thread::current().id() == me {
                *s.lock().unwrap() = super::record(info, &std::backtrace::Backtrace::disabled());
            }
        }));
        let r = std::panic::catch_unwind(|| panic!("zoom {} went wrong", 3));
        std::panic::set_hook(old);
        assert!(r.is_err());
        let text = seen.lock().unwrap().clone();
        assert!(text.contains("zoom 3 went wrong"), "{text}");
        // Windows writes the path with backslashes.
        assert!(text.replace('\\', "/").contains("src/utils/crash.rs:"), "{text}");
        assert!(text.contains(env!("CARGO_PKG_VERSION")), "{text}");
    }
}
