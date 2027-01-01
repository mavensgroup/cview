// src/lib.rs
//
// Crate root for CView. Everything lives here so that the GUI binary
// (`src/main.rs`) and out-of-tree consumers (integration tests, the
// `corpus_audit` tool) share a single compiled copy of the modules.

use gtk4::prelude::*;
use gtk4::Box as GtkBox;
use gtk4::{
    Application, ApplicationWindow, Frame, Label, Notebook, Orientation, Revealer,
    RevealerTransitionType, ScrolledWindow, TextView,
};
use std::cell::RefCell;
use std::rc::Rc;

// Declare modules
pub mod config;
pub mod io;
pub mod menu;
pub mod model;
pub mod panels;
pub mod physics;
pub mod rendering;
pub mod state;
pub mod ui;
pub mod utils;

use state::AppState;
use ui::interactions::setup_interactions;
use utils::console;

/// Launch the CView GTK application. This is the entire body of the
/// `cview` binary; it is exposed here so the crate root stays a library.
pub fn run() {
    utils::crash::install();
    utils::file_chooser::init_launch_dir();
    // A debugging snapshot run (CVIEW_PLAYER_SNAPSHOT, CVIEW_CD_FIGURE, CVIEW_CD_SNAPSHOT, CVIEW_BANDS_SNAPSHOT, CVIEW_BSF_SNAPSHOT,
    // CVIEW_DOS_SNAPSHOT, CVIEW_ANALYSIS_SNAPSHOT) must be its own
    // instance: it quits when done, and must not hand its file to a running
    // CView.
    let mut flags = gtk4::gio::ApplicationFlags::HANDLES_OPEN;
    if std::env::var_os("CVIEW_PLAYER_SNAPSHOT").is_some()
        || std::env::var_os("CVIEW_CD_FIGURE").is_some()
        || std::env::var_os("CVIEW_CD_SNAPSHOT").is_some()
        || std::env::var_os("CVIEW_BANDS_SNAPSHOT").is_some()
        || std::env::var_os("CVIEW_BSF_SNAPSHOT").is_some()
        || std::env::var_os("CVIEW_DOS_SNAPSHOT").is_some()
        || std::env::var_os("CVIEW_ANALYSIS_SNAPSHOT").is_some()
    {
        flags |= gtk4::gio::ApplicationFlags::NON_UNIQUE;
    }
    let app = Application::builder()
        .application_id("org.mavensgroup.cview")
        .flags(flags)
        .build();

    app.connect_activate(|app| {
        build_ui(app);
    });
    app.connect_open(|app, files, _hint| open_files(app, files));

    app.run();
    // Reached only at a normal exit.
    utils::crash::clear_pending();
}

thread_local! {
    /// The most recently built window, used to open files passed on the
    /// command line. Holds only weak references, so a closed window is
    /// detected rather than kept alive.
    static LATEST_WINDOW: RefCell<Option<menu::actions_file::OpenContext>> = const { RefCell::new(None) };
}

fn build_ui(app: &Application) -> menu::actions_file::OpenContext {
    // Initialize libadwaita so Adwaita widgets (e.g. the About dialog) and the
    // Adwaita stylesheet are available. Must run before any widget is built.
    if let Err(e) = adw::init() {
        eprintln!("Failed to initialize libadwaita: {}", e);
    }

    // App-wide stylesheet (tonal surfaces, radii, sliders). After adw::init so
    // the theme's named colors exist; before any widget is built.
    ui::style::load();

    gtk4::Window::set_default_icon_name("org.mavensgroup.cview");

    // 1. Initialize State
    let (initial_state, _startup_log) = AppState::new_with_log();
    let state = Rc::new(RefCell::new(initial_state));

    let window = ApplicationWindow::builder()
        .application(app)
        .title("CView - Crystal Structure Viewer")
        .default_width(1200)
        .default_height(800)
        .build();

    // --- LAYOUT ---
    let root_vbox = GtkBox::new(Orientation::Vertical, 0);
    window.set_child(Some(&root_vbox));

    let main_hbox = GtkBox::new(Orientation::Horizontal, 0);

    // Right Panel
    let right_vbox = GtkBox::new(Orientation::Vertical, 0);
    right_vbox.set_hexpand(true);

    // --- VIEW NOTEBOOK (TABBED INTERFACE) ---
    let view_notebook = Notebook::new();
    view_notebook.set_vexpand(true);
    view_notebook.set_scrollable(true);

    // --- CONSOLE NOTEBOOK ---
    let console_notebook = Notebook::new();
    console_notebook.set_height_request(200);

    // Tab 1: Structure Info (was "Interactions")
    let info_view = TextView::builder()
        .editable(false)
        .cursor_visible(false)
        .monospace(true)
        .left_margin(10)
        .right_margin(10)
        .top_margin(10)
        .bottom_margin(10)
        .build();
    let scroll_info = ScrolledWindow::builder().child(&info_view).build();
    console_notebook.append_page(&scroll_info, Some(&Label::new(Some("Structure Info"))));

    // Tab 2: System Log
    let log_view = TextView::builder()
        .editable(false)
        .cursor_visible(false)
        .monospace(true)
        .margin_top(10)
        .margin_bottom(10)
        .margin_start(10)
        .margin_end(10)
        .build();

    // Initialize the Rust `log` crate logger → System Log tab
    if let Err(e) = utils::logger::init(&log_view) {
        eprintln!("Failed to initialize logger: {}", e);
    }

    // Initialize the centralized console system
    console::init(&info_view, &log_view);
    utils::crash::report_last();

    console::log_info("CView started.");

    let scroll_logs = ScrolledWindow::builder().child(&log_view).build();
    console_notebook.append_page(&scroll_logs, Some(&Label::new(Some("System Log"))));
    ui::measure_bar::attach(&console_notebook, 0, &state);

    let info_frame = Frame::new(None);
    info_frame.set_child(Some(&console_notebook));

    right_vbox.append(&view_notebook);
    right_vbox.append(&info_frame);

    // --- INITIAL TAB SETUP ---
    let (first_da, first_tab_box) = ui::create_tab_content(state.clone(), 0);
    ui::add_closable_tab(&view_notebook, &first_tab_box, "Untitled", state.clone());

    // --- LEFT PANEL (Sidebar) ---
    use panels::sidebar;
    let (sidebar_widget, atom_list_box, sidebar_handles) =
        sidebar::build(state.clone(), &view_notebook);
    let sidebar_handles = std::rc::Rc::new(sidebar_handles);

    let sidebar_revealer = Revealer::builder()
        .transition_type(RevealerTransitionType::SlideRight)
        .child(&sidebar_widget)
        .reveal_child(true)
        .build();

    sidebar_widget.set_width_request(300);
    sidebar_widget.set_hexpand(false);
    main_hbox.append(&sidebar_revealer);
    main_hbox.append(&right_vbox);

    // --- MENU BAR ---
    let menu_bar = menu::build_menu_and_actions(
        app,
        &window,
        state.clone(),
        &view_notebook,
        &first_da,
        &atom_list_box,
        sidebar_handles.clone(),
    );

    // --- ACTIONS ---

    // 1. Toggle Sidebar (F9)
    let toggle_action = gtk4::gio::SimpleAction::new("toggle_sidebar", None);
    let rev_weak = sidebar_revealer.downgrade();
    toggle_action.connect_activate(move |_, _| {
        if let Some(rev) = rev_weak.upgrade() {
            rev.set_reveal_child(!rev.reveals_child());
        }
    });
    app.add_action(&toggle_action);
    app.set_accels_for_action("app.toggle_sidebar", &["F9"]);

    // 2. Quit
    let quit_action = gtk4::gio::SimpleAction::new("quit", None);
    let win_weak_q = window.downgrade();
    let state_quit = state.clone();
    quit_action.connect_activate(move |_, _| {
        let msg = state_quit.borrow().save_config();
        console::log_info(&msg);
        if let Some(win) = win_weak_q.upgrade() {
            win.close();
        }
    });
    app.add_action(&quit_action);

    // 3. Close Tab (Ctrl+W)
    let close_tab_action = gtk4::gio::SimpleAction::new("close_tab", None);
    let nb_close = view_notebook.downgrade();
    let st_close = state.clone();

    close_tab_action.connect_activate(move |_, _| {
        if let Some(nb) = nb_close.upgrade() {
            if let Some(page_idx) = nb.current_page() {
                st_close.borrow_mut().remove_tab(page_idx as usize);
                nb.remove_page(Some(page_idx));
            }
        }
    });
    app.add_action(&close_tab_action);
    app.set_accels_for_action("app.close_tab", &["<Primary>w"]);

    // --- ASSEMBLE ---
    root_vbox.append(&menu_bar);
    root_vbox.append(&main_hbox);

    // --- INTERACTIONS ---
    setup_interactions(&window, state.clone(), &first_da, sidebar_handles.clone());

    // --- TAB SWITCHING LOGIC ---
    let state_nb = state.clone();
    let handles_nb = sidebar_handles.clone();
    view_notebook.connect_switch_page(move |_, _, page_num| {
        let mut st = state_nb.borrow_mut();
        st.active_tab_index = page_num as usize;
        // Newly-active tab has its own ViewState; push it into the sliders.
        handles_nb.sync_from_view(&st.active_tab().view);
        menu::actions_trajectory::refresh_enabled(&st);
    });

    window.present();

    // Files passed on the command line, including to a second `cview`
    // process, arrive through the `open` signal and load in this window.
    let open_ctx = menu::actions_file::OpenContext {
        state: Rc::downgrade(&state),
        notebook: view_notebook.downgrade(),
        atom_box: atom_list_box.downgrade(),
        window: window.downgrade(),
        handles: sidebar_handles.clone(),
    };
    LATEST_WINDOW.with(|latest| *latest.borrow_mut() = Some(open_ctx.clone()));
    open_ctx
}

/// Open files given on the command line in the most recent window, creating
/// one if none is open. GTK forwards a second launch's files here, so
/// `cview file.cif` loads into the running CView instead of being ignored.
fn open_files(app: &Application, files: &[gtk4::gio::File]) {
    let existing = LATEST_WINDOW
        .with(|latest| latest.borrow().clone())
        .filter(|ctx| ctx.window.upgrade().is_some());
    let ctx = existing.unwrap_or_else(|| build_ui(app));
    if let Some(window) = ctx.window.upgrade() {
        window.present();
    }
    for file in files {
        match file.path() {
            Some(path) => {
                let path = path.to_string_lossy();
                console::log_info(&format!("CLI: Opening '{}'", path));
                menu::actions_file::open_path(&ctx, &path);
            }
            None => console::log_error(&format!("Cannot open '{}': not a local file", file.uri())),
        }
    }
}
