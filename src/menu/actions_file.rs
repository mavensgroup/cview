// src/menu/actions_file.rs

use crate::io;
use crate::panels::sidebar::SidebarHandles;
use crate::state::AppState;
use crate::ui::create_tab_content;
use crate::ui::preferences::show_preferences_window;
use crate::utils::{console, report};
use gtk4::prelude::*;
use gtk4::{
    Application, ApplicationWindow, DrawingArea, FileChooserAction, FileChooserNative, FileFilter,
    Label, Notebook, ResponseType,
};
use std::cell::RefCell;
use std::rc::Rc;

/// Everything `open_path` needs to put a loaded file on screen. All weak, so
/// a load that finishes after its window closed does nothing.
#[derive(Clone)]
pub struct OpenContext {
    pub state: std::rc::Weak<RefCell<AppState>>,
    pub notebook: gtk4::glib::WeakRef<Notebook>,
    pub atom_box: gtk4::glib::WeakRef<gtk4::Box>,
    pub window: gtk4::glib::WeakRef<ApplicationWindow>,
    pub handles: Rc<SidebarHandles>,
}

/// Open `path`: read it on a worker thread (an MD trajectory can be hundreds
/// of MB), then show it in the current tab if that is the empty placeholder,
/// otherwise in a new tab.
pub fn open_path(ctx: &OpenContext, path_str: &str) {
    let Some(st_rc) = ctx.state.upgrade() else { return };
    crate::utils::file_chooser::remember_file(std::path::Path::new(path_str));
    let scripted = ["CVIEW_CD_FIGURE", "CVIEW_CD_SNAPSHOT"].iter().any(|v| std::env::var_os(v).is_some());
    if scripted || io::volumetric::is_volumetric_file(path_str) {
        // Volumetric file (XSF 3D datagrid, Gaussian Cube, QE pp.x filplot) or
        // scripted charge-density figure: open in the Charge Density window.
        if let Some(win) = ctx.window.upgrade() {
            crate::ui::analysis::window::show_charge_density_window_with(&win, st_rc, Some(std::path::Path::new(path_str)));
        }
        return;
    }
    if io::sprkkr_bsf::sniff(path_str) {
        // A Bloch spectral function: the Post-process window.
        if let Some(win) = ctx.window.upgrade() {
            crate::ui::bsf_window::show(&win, st_rc, Some(std::path::PathBuf::from(path_str)));
        }
        return;
    }
    if io::bxsf::sniff(path_str) {
        // Bands on a k-grid: the Post-process window.
        if let Some(win) = ctx.window.upgrade() {
            crate::ui::fermi_window::show(&win, st_rc, Some(std::path::PathBuf::from(path_str)));
        }
        return;
    }
    if io::is_bands_file(path_str) {
        // An EIGENVAL or PROCAR: the Post-process window.
        if let Some(win) = ctx.window.upgrade() {
            crate::ui::bands_window::show(&win, st_rc, Some(std::path::PathBuf::from(path_str)));
        }
        return;
    }
    if io::is_dos_file(path_str) {
        // A density of states, not a structure: the Post-process window.
        if let Some(win) = ctx.window.upgrade() {
            crate::ui::dos_window::show(&win, st_rc, Some(std::path::PathBuf::from(path_str)));
        }
        return;
    }
    let filename = std::path::Path::new(path_str)
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_string();
    let choice = st_rc.borrow().config.open_frame;
    let worker_path = path_str.to_string();
    let worker_path_shown = worker_path.clone();
    let ctx = ctx.clone();
    let started = std::time::Instant::now();
    let job = crate::utils::task::spawn(
        move |_cancel| Some(io::load_document(&worker_path, choice)),
        move |result| match result {
            Ok(doc) => show_document(&ctx, &filename, &worker_path_shown, doc, started.elapsed()),
            Err(e) => console::log_error(&format!("Error loading '{}': {}", filename, e)),
        },
    );
    st_rc.borrow_mut().load_jobs.push(job);
}

fn show_document(ctx: &OpenContext, filename: &str, path: &str, doc: io::Document, took: std::time::Duration) {
    let io::Document { structure, trajectory, frame, topology } = doc;
    let trajectory = trajectory.map(Rc::new);
    let molecules = topology.as_ref().map(|t| (t.n_molecules, t.bonds.len()));
    let Some(tab_index) = place_structure(ctx, filename, structure, trajectory.clone(), frame, topology) else {
        return;
    };

    if let Some(st) = ctx.state.upgrade() {
        if let Some(t) = st.borrow_mut().tabs.get_mut(tab_index) {
            t.source_path = Some(std::path::PathBuf::from(path));
        }
    }
    console::log_info(&format!("Loaded: {} ({:.2} s)", filename, took.as_secs_f64()));
    if std::env::var_os("CVIEW_BANDS_SNAPSHOT").is_some() {
        // Debugging aid: open the Band Structure window (it saves itself).
        gtk4::glib::idle_add_local_once(|| {
            if let Some(app) = gtk4::gio::Application::default() {
                app.activate_action("open_bands", None);
            }
        });
    }
    if std::env::var_os("CVIEW_ANALYSIS_SNAPSHOT").is_some() {
        // Debugging aid: open the Analysis window (it saves itself).
        gtk4::glib::idle_add_local_once(|| {
            if let Some(app) = gtk4::gio::Application::default() {
                app.activate_action("analysis_symmetry", None);
            }
        });
    }
    if trajectory.is_some() && std::env::var_os("CVIEW_PLAYER_SNAPSHOT").is_some() {
        // Debugging aid: open the player straight away (it saves itself).
        gtk4::glib::idle_add_local_once(|| {
            if let Some(app) = gtk4::gio::Application::default() {
                app.activate_action("trajectory_player", None);
            }
        });
    }
    if let Some(t) = &trajectory {
        console::log_info(&format!(
            "{}: {} frames ({}); showing frame {}. Structure \u{2192} Trajectory Player to play them.",
            filename,
            t.len(),
            t.format,
            frame + 1
        ));
    }
    let Some(st_rc) = ctx.state.upgrade() else { return };
    let s = st_rc.borrow();
    if let Some((n_mol, n_bonds)) = molecules {
        console::log_info(&molecules_message(filename, n_mol, n_bonds, s.tabs.get(tab_index)));
    }
    if let Some(strc) = s.tabs.get(tab_index).and_then(|t| t.structure.as_ref()) {
        console::info_report(&report::structure_summary(strc, filename));
    }
}

/// LAMMPS files: dumps (`.dat` is used for both) and data files.
const LAMMPS_PATTERNS: [&str; 7] = ["*.dump", "*.lammpstrj", "*.dat", "*.data", "*.lmp", "*.lammps", "data.*"];

/// Give the current tab the elements, molecules and bonds of the LAMMPS
/// data file at `path` (read and applied to every frame on a worker). Like
/// opening a file, this resets the tab's undo history.
pub fn load_topology(ctx: &OpenContext, path: &str) {
    use crate::io::{lammps_data, lammps_dump::AtomInfo};
    let Some(st_rc) = ctx.state.upgrade() else { return };
    let (traj, info, had_traj, frame, n, tab_index) = {
        let s = st_rc.borrow();
        let tab = s.active_tab();
        let Some(structure) = &tab.structure else {
            console::log_error("Load LAMMPS Topology: open the dump first, then its data file");
            return;
        };
        let n = structure.atoms.len();
        let from_traj = tab.trajectory.as_ref().filter(|t| t.species.len() == n);
        let traj = match from_traj {
            Some(t) => (**t).clone(),
            None => lammps_data::single_frame(structure),
        };
        // Molecule IDs the tab already has (a dump's `mol` column).
        let mol = tab.topology().map(|t| t.molecule.iter().map(|&m| m as i64).collect());
        let frame = if from_traj.is_some() { tab.trajectory_frame } else { 0 };
        (traj, AtomInfo { ids: None, mol }, from_traj.is_some(), frame, n, s.active_tab_index)
    };
    let name = std::path::Path::new(path).file_name().unwrap_or_default().to_string_lossy().to_string();
    let worker_path = path.to_string();
    let ctx = ctx.clone();
    let job = crate::utils::task::spawn(
        move |_cancel| {
            Some((|| {
                let d = lammps_data::parse(&worker_path).map_err(|e| e.to_string())?;
                let mut traj = traj;
                let topo = lammps_data::attach(&mut traj, &info, Some(&d))?;
                Ok::<_, String>((traj, topo))
            })())
        },
        move |result| match result {
            Ok((traj, topo)) => apply_topology(&ctx, tab_index, n, traj, had_traj, frame, topo, &name),
            Err(e) => console::log_error(&format!("Load LAMMPS Topology: {name}: {e}")),
        },
    );
    st_rc.borrow_mut().load_jobs.push(job);
}

#[allow(clippy::too_many_arguments)]
fn apply_topology(
    ctx: &OpenContext,
    tab_index: usize,
    n: usize,
    traj: crate::model::trajectory::Trajectory,
    had_traj: bool,
    frame: usize,
    topo: Option<crate::model::topology::Topology>,
    name: &str,
) {
    let Some(st_rc) = ctx.state.upgrade() else { return };
    let summary = topo.as_ref().map(|t| (t.n_molecules, t.bonds.len()));
    {
        let mut s = st_rc.borrow_mut();
        // The tab may have been closed or changed while the file was read.
        let Some(tab) = s.tabs.get_mut(tab_index).filter(|t| t.structure.as_ref().is_some_and(|x| x.atoms.len() == n)) else {
            console::log_warn(&format!("Load LAMMPS Topology: the tab changed while {name} was read; nothing applied"));
            return;
        };
        let Some(structure) = traj.structure_at(frame.min(traj.len().saturating_sub(1))) else { return };
        tab.original_structure = Some(structure.clone());
        tab.structure = Some(structure);
        tab.history.clear();
        tab.interaction.selected.clear();
        tab.invalidate_derived();
        tab.trajectory = had_traj.then(|| Rc::new(traj));
        tab.style_generic_species();
        tab.set_topology(topo);
    }
    let s = st_rc.borrow();
    match summary {
        Some((n_mol, n_bonds)) => console::log_info(&molecules_message(name, n_mol, n_bonds, s.tabs.get(tab_index))),
        None => console::log_warn(&format!("{name} gives no molecules or bonds")),
    }
    drop(s);
    if let (Some(nb), Some(ab)) = (ctx.notebook.upgrade(), ctx.atom_box.upgrade()) {
        crate::panels::sidebar::refresh_atom_list(&ab, st_rc.clone(), &nb);
        if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
            da.queue_draw();
        }
    }
}

/// What a file's topology gave, and where to change the molecular view.
fn molecules_message(filename: &str, n_mol: u32, n_bonds: usize, tab: Option<&crate::state::TabState>) -> String {
    use crate::state::MolRepr;
    let shown = match tab.map(|t| t.molecular.repr) {
        Some(MolRepr::Backbone) => "showing chains as tubes; ",
        Some(MolRepr::Lines) => "showing bonds as lines; ",
        _ => "",
    };
    let bonds = if n_bonds > 0 {
        format!("{n_bonds} bonds from the file")
    } else {
        "no bonds (put the LAMMPS data file beside the dump, or File \u{2192} Load LAMMPS Topology)".to_string()
    };
    format!(
        "{filename}: {n_mol} molecule(s), {bonds}; molecules made whole across the box. {shown}change it under Molecules in the sidebar"
    )
}

/// Put `structure` on screen: in the current tab if that is the empty
/// placeholder, otherwise in a new tab, which becomes current. Refreshes the
/// sidebar; logs nothing. Returns the tab index used.
pub fn place_structure(
    ctx: &OpenContext,
    filename: &str,
    structure: crate::model::Structure,
    trajectory: Option<Rc<crate::model::trajectory::Trajectory>>,
    frame: usize,
    topology: Option<crate::model::topology::Topology>,
) -> Option<usize> {
    let st_rc = ctx.state.upgrade()?;
    let tab_index: usize;
    let replace_current_tab;

    {
        let mut s = st_rc.borrow_mut();
        let is_replace_mode = if s.tabs.is_empty() {
            false
        } else {
            let t = s.active_tab();
            t.structure.is_none() && t.file_name == "Untitled"
        };

        if is_replace_mode {
            let tab = s.active_tab_mut();
            tab.original_structure = Some(structure.clone());
            tab.structure = Some(structure);
            tab.file_name = filename.to_string();
            // Replacing the structure in-place must reset every per-tab piece
            // of state that referred to the previous structure — otherwise old
            // selections appear as "pre-highlighted" atoms on the new one.
            tab.interaction.selected.clear();
            tab.history.clear();
            tab.miller_planes.clear();
            tab.kpath_result = None;
            tab.void_result = None;
            tab.invalidate_derived();
            tab.style_generic_species();
            replace_current_tab = true;
            tab_index = s.active_tab_index;
        } else {
            s.add_tab(structure, filename.to_string());
            replace_current_tab = false;
            tab_index = s.tabs.len() - 1;
        }
        let tab = &mut s.tabs[tab_index];
        tab.trajectory = trajectory;
        tab.trajectory_frame = frame;
        tab.set_topology(topology);
    }

    if let Some(nb) = ctx.notebook.upgrade() {
        if replace_current_tab {
            if let Some(page) = nb.nth_page(nb.current_page()) {
                if let Some(lbl_box) = nb.tab_label(&page) {
                    if let Some(bx) = lbl_box.downcast_ref::<gtk4::Box>() {
                        if let Some(first_child) = bx.first_child() {
                            if let Some(l) = first_child.downcast_ref::<Label>() {
                                l.set_text(filename);
                            }
                        }
                    } else if let Some(l) = lbl_box.downcast_ref::<Label>() {
                        l.set_text(filename);
                    }
                }
            }
            if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                da.queue_draw();
            }
        } else {
            let (new_da, container) = create_tab_content(st_rc.clone(), tab_index);
            crate::ui::add_closable_tab(&nb, &container, filename, st_rc.clone());
            container.show();
            if let Some(w) = ctx.window.upgrade() {
                crate::ui::setup_interactions(&w, st_rc.clone(), &new_da, ctx.handles.clone());
            }
            nb.set_current_page(Some(tab_index as u32));
        }
    }

    // Refresh sidebar & log
    if let (Some(nb), Some(ab)) = (ctx.notebook.upgrade(), ctx.atom_box.upgrade()) {
        crate::panels::sidebar::refresh_atom_list(&ab, st_rc.clone(), &nb);
    }
    crate::menu::actions_trajectory::refresh_enabled(&st_rc.borrow());
    Some(tab_index)
}

pub fn setup(
    app: &Application,
    window: &ApplicationWindow,
    state: Rc<RefCell<AppState>>,
    notebook: &Notebook,
    drawing_area: &DrawingArea,
    atom_list_box: &gtk4::Box,
    sidebar_handles: Rc<SidebarHandles>,
) {
    // --- SPACE GROUP BUILDER (new structure / edit the active one) ---
    for (name, mode) in [
        ("new_spacegroup", crate::ui::spacegroup_builder::Mode::New),
        ("edit_spacegroup", crate::ui::spacegroup_builder::Mode::Edit),
    ] {
        let action = gtk4::gio::SimpleAction::new(name, None);
        let ctx = OpenContext {
            state: Rc::downgrade(&state),
            notebook: notebook.downgrade(),
            atom_box: atom_list_box.downgrade(),
            window: window.downgrade(),
            handles: sidebar_handles.clone(),
        };
        action.connect_activate(move |_, _| {
            if let Some(win) = ctx.window.upgrade() {
                crate::ui::spacegroup_builder::show(&win, ctx.clone(), mode);
            }
        });
        app.add_action(&action);
    }

    let topo_handles = sidebar_handles.clone();

    // --- OPEN ACTION ---
    let open_action = gtk4::gio::SimpleAction::new("open", None);

    let win_weak = window.downgrade();
    let state_weak = Rc::downgrade(&state);
    let notebook_weak = notebook.downgrade();
    let atom_box_weak = atom_list_box.downgrade();

    open_action.connect_activate(move |_, _| {
        let win = match win_weak.upgrade() {
            Some(w) => w,
            None => return,
        };

        let dialog = FileChooserNative::new(
            Some("Open Structure File"),
            Some(&win),
            FileChooserAction::Open,
            Some("Open"),
            Some("Cancel"),
        );

        // ── Filters ──
        let filter_struct = FileFilter::new();
        filter_struct.set_name(Some("All Supported Formats"));
        filter_struct.add_pattern("*.cif");
        filter_struct.add_pattern("*.mcif");
        filter_struct.add_pattern("*.ovf");
        filter_struct.add_pattern("*.omf");
        filter_struct.add_pattern("*.ohf");
        filter_struct.add_pattern("*.CIF");
        filter_struct.add_pattern("*.xyz");
        filter_struct.add_pattern("*.pdb");
        filter_struct.add_pattern("*.ent");
        filter_struct.add_pattern("POSCAR");
        filter_struct.add_pattern("POSCAR*");
        filter_struct.add_pattern("poscar");
        filter_struct.add_pattern("poscar*");
        filter_struct.add_pattern("CONTCAR");
        filter_struct.add_pattern("CONTCAR*");
        filter_struct.add_pattern("contcar");
        filter_struct.add_pattern("contcar*");
        filter_struct.add_pattern("*.vasp");
        filter_struct.add_pattern("*.VASP");
        filter_struct.add_pattern("*.pot");
        filter_struct.add_pattern("*.pot_*");
        filter_struct.add_pattern("*.sys");
        filter_struct.add_pattern("*.inp");
        filter_struct.add_pattern("*.in");
        filter_struct.add_pattern("*.pwi");
        filter_struct.add_pattern("*.qe");
        filter_struct.add_pattern("*.out");
        filter_struct.add_pattern("*.log");
        filter_struct.add_pattern("vasprun*");
        filter_struct.add_pattern("*.xml");
        filter_struct.add_pattern("*.dump");
        filter_struct.add_pattern("*.lammpstrj");
        filter_struct.add_pattern("*.dat");
        filter_struct.add_pattern("*.data");
        filter_struct.add_pattern("*.lmp");
        filter_struct.add_pattern("*.lammps");
        filter_struct.add_pattern("data.*");
        dialog.add_filter(&filter_struct);

        let f_lmp = FileFilter::new();
        f_lmp.set_name(Some("LAMMPS dump or data file (*.dump, *.lammpstrj, *.data, *.lmp, *.dat)"));
        for p in LAMMPS_PATTERNS {
            f_lmp.add_pattern(p);
        }
        dialog.add_filter(&f_lmp);

        let f_cif = FileFilter::new();
        f_cif.set_name(Some("CIF / magnetic CIF (*.cif, *.mcif)"));
        f_cif.add_pattern("*.cif");
        f_cif.add_pattern("*.CIF");
        f_cif.add_pattern("*.mcif");
        dialog.add_filter(&f_cif);

        let f_ovf = FileFilter::new();
        f_ovf.set_name(Some("Magnetization, mumax3 / OOMMF / Spirit (*.ovf, *.omf, *.ohf)"));
        f_ovf.add_pattern("*.ovf");
        f_ovf.add_pattern("*.omf");
        f_ovf.add_pattern("*.ohf");
        dialog.add_filter(&f_ovf);

        let f_vasp = FileFilter::new();
        f_vasp.set_name(Some("VASP (POSCAR, CONTCAR, *.vasp, vasprun.xml)"));
        f_vasp.add_pattern("vasprun*");
        f_vasp.add_pattern("*.xml");
        f_vasp.add_pattern("POSCAR");
        f_vasp.add_pattern("POSCAR*");
        f_vasp.add_pattern("poscar");
        f_vasp.add_pattern("poscar*");
        f_vasp.add_pattern("CONTCAR");
        f_vasp.add_pattern("CONTCAR*");
        f_vasp.add_pattern("contcar");
        f_vasp.add_pattern("contcar*");
        f_vasp.add_pattern("*.vasp");
        f_vasp.add_pattern("*.VASP");
        dialog.add_filter(&f_vasp);

        let f_xyz = FileFilter::new();
        f_xyz.set_name(Some("XYZ (*.xyz)"));
        f_xyz.add_pattern("*.xyz");
        dialog.add_filter(&f_xyz);

        let f_pdb = FileFilter::new();
        f_pdb.set_name(Some("PDB (*.pdb, *.ent)"));
        f_pdb.add_pattern("*.pdb");
        f_pdb.add_pattern("*.ent");
        dialog.add_filter(&f_pdb);

        let f_spr = FileFilter::new();
        f_spr.set_name(Some("SPR-KKR (*.pot, *.sys, *.inp)"));
        f_spr.add_pattern("*.pot");
        f_spr.add_pattern("*.sys");
        f_spr.add_pattern("*.inp");
        dialog.add_filter(&f_spr);

        let f_qe = FileFilter::new();
        f_qe.set_name(Some("Quantum ESPRESSO (*.in, *.pwi, *.qe, *.out)"));
        f_qe.add_pattern("*.in");
        f_qe.add_pattern("*.pwi");
        f_qe.add_pattern("*.qe");
        f_qe.add_pattern("*.out");
        f_qe.add_pattern("*.log");
        dialog.add_filter(&f_qe);

        let filter_any = FileFilter::new();
        filter_any.set_name(Some("All Files"));
        filter_any.add_pattern("*");
        dialog.add_filter(&filter_any);

        let state_inner = state_weak.clone();
        let nb_inner = notebook_weak.clone();
        let atom_box_inner = atom_box_weak.clone();
        let win_weak_inner = win.downgrade();
        let handles_inner = sidebar_handles.clone();

        dialog.connect_response(move |d, response| {
            if response == ResponseType::Accept {
                if let Some(file) = d.file() {
                    if let Some(path) = file.path() {
                        let path_str = path.to_string_lossy().to_string();
                        open_path(
                            &OpenContext {
                                state: state_inner.clone(),
                                notebook: nb_inner.clone(),
                                atom_box: atom_box_inner.clone(),
                                window: win_weak_inner.clone(),
                                handles: handles_inner.clone(),
                            },
                            &path_str,
                        );
                    }
                }
            }
            d.destroy();
        });
        crate::utils::file_chooser::show(&dialog);
    });
    app.add_action(&open_action);

    // --- LOAD LAMMPS TOPOLOGY ---
    // Elements, molecules and bonds for the current tab from a LAMMPS data
    // file, when it was not found beside the dump.
    let topo_action = gtk4::gio::SimpleAction::new("load_topology", None);
    let topo_ctx = OpenContext {
        state: Rc::downgrade(&state),
        notebook: notebook.downgrade(),
        atom_box: atom_list_box.downgrade(),
        window: window.downgrade(),
        handles: topo_handles,
    };
    topo_action.connect_activate(move |_, _| {
        let Some(win) = topo_ctx.window.upgrade() else { return };
        let dialog = FileChooserNative::new(
            Some("Load LAMMPS Topology (data file)"),
            Some(&win),
            FileChooserAction::Open,
            Some("Load"),
            Some("Cancel"),
        );
        let f = FileFilter::new();
        f.set_name(Some("LAMMPS data file (*.data, *.lmp, *.lammps, *.dat, data.*)"));
        for p in ["*.data", "*.lmp", "*.lammps", "*.dat", "data.*"] {
            f.add_pattern(p);
        }
        dialog.add_filter(&f);
        let any = FileFilter::new();
        any.set_name(Some("All Files"));
        any.add_pattern("*");
        dialog.add_filter(&any);
        let ctx = topo_ctx.clone();
        dialog.connect_response(move |d, response| {
            if response == ResponseType::Accept {
                if let Some(path) = d.file().and_then(|f| f.path()) {
                    load_topology(&ctx, &path.to_string_lossy());
                }
            }
            d.destroy();
        });
        crate::utils::file_chooser::show(&dialog);
    });
    app.add_action(&topo_action);

    // --- SAVE AS ---
    let act_save = gtk4::gio::SimpleAction::new("save_as", None);
    let win_weak_s = window.downgrade();
    let state_weak_s = Rc::downgrade(&state);

    act_save.connect_activate(move |_, _| {
        let win = match win_weak_s.upgrade() {
            Some(w) => w,
            None => return,
        };

        let dialog = FileChooserNative::new(
            Some("Save Structure As"),
            Some(&win),
            FileChooserAction::Save,
            Some("Save"),
            Some("Cancel"),
        );

        let f_cif = FileFilter::new();
        f_cif.set_name(Some("CIF File (*.cif)"));
        f_cif.add_pattern("*.cif");
        dialog.add_filter(&f_cif);

        let f_vasp = FileFilter::new();
        f_vasp.set_name(Some("VASP POSCAR (*.vasp)"));
        f_vasp.add_pattern("POSCAR");
        f_vasp.add_pattern("*.vasp");
        dialog.add_filter(&f_vasp);

        let f_pot = FileFilter::new();
        f_pot.set_name(Some("SPR-KKR Potential (*.pot)"));
        f_pot.add_pattern("*.pot");
        dialog.add_filter(&f_pot);

        let f_qe = FileFilter::new();
        f_qe.set_name(Some("Quantum ESPRESSO Input (*.in)"));
        f_qe.add_pattern("*.in");
        f_qe.add_pattern("*.qe");
        dialog.add_filter(&f_qe);

        let f_xyz = FileFilter::new();
        f_xyz.set_name(Some("XYZ File (*.xyz)"));
        f_xyz.add_pattern("*.xyz");
        dialog.add_filter(&f_xyz);

        let f_pdb = FileFilter::new();
        f_pdb.set_name(Some("PDB File (*.pdb)"));
        f_pdb.add_pattern("*.pdb");
        dialog.add_filter(&f_pdb);

        dialog.set_current_name("structure.cif");

        let state_inner = state_weak_s.clone();
        dialog.connect_response(move |d, r| {
            if r == ResponseType::Accept {
                if let Some(f) = d.file() {
                    if let Some(p) = f.path() {
                        if let Some(st) = state_inner.upgrade() {
                            let s = st.borrow();
                            if !s.tabs.is_empty() {
                                if let Some(strc) = &s.active_tab().structure {
                                    let path_str = p.to_string_lossy();
                                    match io::save_structure(&path_str, strc) {
                                        Ok(_) => {
                                            console::log_info(&format!("Saved to {}", path_str));
                                        }
                                        Err(e) => {
                                            console::log_error(&format!("Error saving: {}", e));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            d.destroy();
        });
        crate::utils::file_chooser::show(&dialog);
    });
    app.add_action(&act_save);

    // --- EXPORT ACTION (ADVANCED DIALOG) ---
    let act_export = gtk4::gio::SimpleAction::new("export", None);
    let win_weak_e = window.downgrade();
    let state_weak_e = Rc::downgrade(&state);

    act_export.connect_activate(move |_, _| {
        let win = match win_weak_e.upgrade() {
            Some(w) => w,
            None => return,
        };

        let state = match state_weak_e.upgrade() {
            Some(s) => s,
            None => return,
        };

        if state.borrow().tabs.is_empty() {
            return;
        }

        crate::ui::export_dialog::show_export_dialog(&win, state);
    });
    app.add_action(&act_export);

    // --- PREFS & QUIT ---
    let act_pref = gtk4::gio::SimpleAction::new("preferences", None);
    let win_weak_p = window.downgrade();
    let state_weak_p = Rc::downgrade(&state);
    let da_weak_p = drawing_area.downgrade();

    act_pref.connect_activate(move |_, _| {
        if let (Some(w), Some(s), Some(d)) = (
            win_weak_p.upgrade(),
            state_weak_p.upgrade(),
            da_weak_p.upgrade(),
        ) {
            show_preferences_window(&w, s, d);
        }
    });
    app.add_action(&act_pref);

    let act_quit = gtk4::gio::SimpleAction::new("quit", None);
    let win_weak_q = window.downgrade();
    act_quit.connect_activate(move |_, _| {
        if let Some(w) = win_weak_q.upgrade() {
            w.close();
        }
    });
    app.add_action(&act_quit);
}
