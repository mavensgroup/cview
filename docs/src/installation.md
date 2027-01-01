# Installation

CView releases may provide ready-to-install packages. Check the release assets for your platform; package availability can vary by release.

>[!TIP]
>**New to software installation?** Just pick your operating system below and follow the pictures-and-clicks instructions. It's as easy as installing any app!

---

## <i class="fab fa-windows"></i> Windows 10 / 11

### With winget

CView is in the Windows Package Manager. Open PowerShell or Terminal and run:

```powershell
winget install MAVENsResearchGroup.CView
```

winget downloads the installer from the CView Releases page, checks it against its checksum and runs it. Windows may ask for administrator permission. To update later, run `winget upgrade MAVENsResearchGroup.CView`.

>[!NOTE]
>A new release reaches winget some time after it appears on the Releases page. `winget show MAVENsResearchGroup.CView` tells which version it offers. For the newest one, use the installer below.

### Step-by-Step Installation

1. **Download the installer**
   - Go to: [**CView Releases**](https://github.com/mavensgroup/cview/releases/latest)
   - Click on: **`cview-installer.exe`** (19.8 MB)
   - The file will download to your Downloads folder

2. **Run the installer**
   - Find `cview-installer.exe` in your Downloads folder
   - Double-click it to start installation

3. **Handle the security warning** (if it appears)
   - Windows might show: *"Windows protected your PC"*
   - Click **"More info"**
   - Then click **"Run anyway"**

   >[!NOTE]
   >The installer is not code-signed, so Windows SmartScreen shows it as coming from an "Unknown publisher". This is expected for small open-source projects: a signing certificate costs money, and the free programmes for open-source software are limited to large projects. CView is built from its public source code by GitHub Actions; each release lists a `cview-installer.exe.sha256` checksum you can compare against (`Get-FileHash cview-installer.exe` in PowerShell). Download it only from the [official Releases page](https://github.com/mavensgroup/cview/releases/latest).

4. **Follow the installation wizard**
   - Click "Next" through the steps
   - Choose install location (default is fine)
   - Wait for installation to complete (takes ~30 seconds)

5. **Launch CView**
   - Find "CView" in your Start Menu
   - Or double-click the desktop shortcut (if you chose to create one)

**That's it!** CView is now installed and ready to use.

---

## <i class="fab fa-apple"></i> macOS (Apple Silicon)

CView for macOS needs a Mac with Apple Silicon (M1 or later) and macOS 15 or newer. Version 1.3.7 was the last one with a download for Intel Macs.

### Step-by-Step Installation

1. **Download the disk image**
   - Go to: [**CView Releases**](https://github.com/mavensgroup/cview/releases/latest)
   - Click on: **`cview-macos-arm64.dmg`**
   - The file will download to your Downloads folder

2. **Open the DMG file**
   - Find `cview-macos-arm64.dmg` in Downloads
   - Double-click to open it
   - A new window will appear showing the CView icon

3. **Install CView**
   - **Drag the CView icon** into the **Applications folder** icon
   - Wait for the copy to complete (a few seconds)

4. **First launch security step**

   When you first open CView from Applications, macOS will block it because it's not from the App Store.

   **Option A: Right-click method** (easiest)
   - Find CView in your Applications folder
   - **Right-click** (or Control-click) on CView
   - Select **"Open"** from the menu
   - Click **"Open"** again in the warning dialog

   **Option B: Terminal command** (if right-click doesn't work)
   - Open Terminal (Applications → Utilities → Terminal)
   - Type: `xattr -cr /Applications/CView.app`
   - Press Enter
   - Now open CView normally

5. **Launch CView**
   - Find CView in Applications or use Spotlight (⌘ + Space, type "CView")
   - After the first launch, it will open normally like any Mac app

>[!IMPORTANT]
>The security step is **only needed once**. After that, CView opens normally.

---

## <i class="fab fa-linux"></i> Linux

**File to download**: `cview.flatpak` (1.11 MB)

CView for Linux ships as a Flatpak, which works on **all Linux distributions**.

**One-time setup** (if you haven't used Flatpak before):

```bash
# Ubuntu/Debian
sudo apt install flatpak

# Fedora (already included)
# Nothing needed!

# Arch
sudo pacman -S flatpak

# openSUSE
sudo zypper install flatpak
```

**Install CView**:

```bash
# Download
wget https://github.com/mavensgroup/cview/releases/latest/download/cview.flatpak

# Install (no sudo needed with --user)
flatpak install --user cview.flatpak

# Run CView
flatpak run org.mavensgroup.cview
```

CView will also appear in your applications menu.

>[!NOTE]
>Flatpak runs apps in a secure sandbox. Your files are accessible, but CView is isolated from the rest of your system.

---

## Quick Reference Table

| Operating System | File to Download | Size | Installation Method |
|------------------|------------------|------|---------------------|
| **Windows 10/11** | `cview-installer.exe` | 19.8 MB | Run installer, click "Next", or `winget install MAVENsResearchGroup.CView` |
| **macOS 15+** (Apple Silicon) | `cview-macos-arm64.dmg` | 24 MB | Drag to Applications |
| **Linux** (any distribution) | `cview.flatpak` | 1.11 MB | `flatpak install` |

**Download from**: [**https://github.com/mavensgroup/cview/releases/latest**](https://github.com/mavensgroup/cview/releases/latest)

---

## Build from Source (Advanced Users)

If you want the latest development version or prefer to compile yourself, you can build CView from source.

### Prerequisites

You need:
- **Rust** (1.75 or newer)
- **GTK4 development libraries**
- **Git**

### Install Dependencies

<details>
<summary><b>Ubuntu / Debian</b></summary>

```bash
# Install GTK4 development headers and build tools
sudo apt update
sudo apt install build-essential libgtk-4-dev libadwaita-1-dev git

# Install Rust (if not already installed)
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
source $HOME/.cargo/env
```
</details>

<details>
<summary><b>Fedora / RHEL</b></summary>

```bash
# Install GTK4 and build tools
sudo dnf install gcc gtk4-devel libadwaita-devel git

# Install Rust
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
source $HOME/.cargo/env
```
</details>

<details>
<summary><b>Arch Linux</b></summary>

```bash
# Install dependencies
sudo pacman -S base-devel gtk4 libadwaita git rust

# Rust is now installed
```
</details>

<details>
<summary><b>macOS</b></summary>

```bash
# Install Homebrew if you don't have it
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"

# Install dependencies
brew install rust gtk4 libadwaita git
```
</details>

<details>
<summary><b>Windows (MSYS2)</b></summary>

1. Install MSYS2 from [msys2.org](https://www.msys2.org/)
2. Open "MSYS2 MinGW 64-bit" terminal
3. Run:

```bash
pacman -S mingw-w64-x86_64-gtk4 mingw-w64-x86_64-rust mingw-w64-x86_64-gcc git
```

4. Add `C:\msys64\mingw64\bin` to your Windows PATH
</details>

### Compile and Run

```bash
# Clone the repository
git clone https://github.com/mavensgroup/cview.git
cd cview

# Build and run (release mode for best performance)
cargo run --release
```

**First compilation takes 5-10 minutes** as Rust downloads and compiles all dependencies. Subsequent builds are much faster.

### Install System-Wide (Optional)

```bash
# This installs the binary to ~/.cargo/bin/cview
cargo install --path .

# Make sure ~/.cargo/bin is in your PATH
# Add this to your ~/.bashrc or ~/.zshrc:
export PATH="$HOME/.cargo/bin:$PATH"

# Now you can run CView from anywhere
cview
```

---

## Troubleshooting

### macOS: "CView is damaged and can't be opened"

This means the quarantine flag is still set. Remove it:

```bash
xattr -cr /Applications/CView.app
```

Then try opening CView again.

### Windows: "VCRUNTIME140.dll is missing"

Install the Visual C++ Redistributable:
- Download from: [Microsoft's official site](https://learn.microsoft.com/en-us/cpp/windows/latest-supported-vc-redist)
- Install and restart

### Build from source fails: "gtk4 not found"

Make sure you installed the **development** packages (with `-dev` or `-devel` suffix), not just the runtime libraries.

```bash
# Ubuntu/Debian - WRONG
sudo apt install gtk4

# Ubuntu/Debian - CORRECT
sudo apt install libgtk-4-dev libadwaita-1-dev
```

### Flatpak: "No remote refs found"

Make sure Flathub is added:
```bash
flatpak remote-add --if-not-exists flathub https://flathub.org/repo/flathub.flatpakrepo
```

---

### CView closed unexpectedly

When CView stops because of an error in its own code, it saves what happened in a file called `crash.log`, and at the next start the System Log says so. Please attach that file to your bug report. It holds the CView version, the error and where in the code it happened, and nothing from your files.

| System | Where `crash.log` is |
| :--- | :--- |
| Windows | `%APPDATA%\example\cview\config\crash.log` (paste into the Explorer address bar) |
| macOS | `~/Library/Application Support/com.example.cview/crash.log` |
| Linux (Flatpak) | `~/.var/app/org.mavensgroup.cview/config/cview/crash.log` |
| Linux (built from source) | `~/.config/cview/crash.log` |

If there is no `crash.log`, the cause was outside CView's own code: a graphics driver, for example. On Windows, open **Event Viewer → Windows Logs → Application** and look for an *Application Error* entry for `cview.exe` at that time; its *Faulting module name* and *Exception code* tell us where it happened.

## Still Having Issues?

1. Check the [GitHub Issues](https://github.com/mavensgroup/cview/issues) page
2. Open a new issue with:
   - Your operating system and version
   - The exact error message
   - What you've already tried
3. We'll help you get CView running!

---

## Verifying Your Installation

After installation, launch CView and try:
1. Click **File → Open**
2. Load a sample structure (we include examples in the repository)
3. If you see atoms and can rotate the structure → **Success!**

Welcome to CView! Check out the [User Guide](guide/visualization.md) to get started.
