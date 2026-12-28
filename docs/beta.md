# MolForge 0.5.0 beta: a guide for testers

Thank you for testing MolForge. You will install it on your own Windows PC, run two things, and tell us
everything that went wrong or was confusing, however small. What you report is fixed, or written down as a
known limitation, before the manual is finalised.

It takes about an hour, plus the time your own project runs.

## What you were given

| File | What it is |
|---|---|
| `MolForge-0.5.0-setup.exe` (about 344 MB) | the installer |
| `molforge-ambertools-26.0-win64.zip` (about 1 MB) | the AmberTools programs MolForge uses for GAFF2 typing and RESP fitting. **Do not unzip it**; MolForge installs it |

## 1. Install

1. Run `MolForge-0.5.0-setup.exe`. It installs for your user only, with no administrator rights.
2. Windows says *Windows protected your PC*, because MolForge 0.x is not code-signed. Click **More info**, then
   **Run anyway**.
3. Leave **Add MolForge to your PATH** ticked, so `molforge-cli` works in a terminal.

## 2. First start: the programs MolForge runs

MolForge opens **Tools Setup** by itself when a program it needs is missing.

1. **Install from File…** and pick `molforge-ambertools-26.0-win64.zip`.
2. **Install Missing Essentials** downloads Open Babel and xtb (about 270 MB; every download is checked against a
   pinned checksum).
3. **LAMMPS:** **Open Website** and install the Windows build of LAMMPS 29Aug2024 (stable, update 3), if you do not
   have LAMMPS already. MolForge finds it in its default install folder, or wherever `lmp` is on PATH.
4. **ORCA** (optional, but needed for RESP charges): free for academic use after registering at the ORCA forum.
   Install it in `C:\ORCA_<version>` and MolForge finds it. Without ORCA, MolForge uses Gasteiger charges, which are
   fine for trying the steps but not for property values.

Tools Setup is in **Window › Tools Setup…** whenever you want it again. In a terminal, `molforge-cli tools status`
lists the same programs.

## 3. Run 1: the Chapter 1 path

Open **Help › User Manual** (F1) and follow **Chapter 1, Getting started** from §1.2 to §1.8: an ethanol box,
GAFF2 with RESP charges, a density protocol, a run on this PC, and the density plot.

Please write down:
- whether every step did what the chapter says;
- how long the run took, and the final density with its error;
- anything in the chapter that was wrong, unclear or out of order.

## 4. Run 2: one of your own projects

Pick something you would normally set up by hand: your molecule or monomers, the force field you would use, the
protocol you would run. It does not have to finish on your PC. Exporting it as a job bundle for your cluster
(Chapter 1 §1.9, Chapter 8) counts too.

Please write down what you tried to do, what MolForge could not do, and where you had to work around it.

## 5. How to report a problem

When something goes wrong, use **Help › Report a Problem…** (or `molforge-cli report --note "…"` in a terminal):

1. Describe what you were doing, what you expected and what happened instead.
2. Look through the files in the list. The report holds MolForge's version, your Windows version, the programs it
   found, the plugins and the end of MolForge's log. **It never includes cluster settings, SSH files or
   allocations, and your home folder and user name are replaced by `~` and `<user>`.**
3. **Save Report…** writes a zip to your Desktop. Send it with a line or two by email or chat.

If MolForge shows **Something Went Wrong**, press **Report a Problem…** in that dialog: the error goes into the
report. If MolForge closes by itself, start it again and make a report; the crash is in `crash.log`.

For things that are not errors (confusing wording, a missing feature, a slow step), a short message is enough. Say
which page and which button.

## 6. Known limitations of 0.5.0

- Windows only. Linux and macOS builds come later.
- The installer is not code-signed (step 1.2 above).
- LAMMPS and ORCA are installed by you, from their own websites.
- Gaussian `.fchk` files and Gaussian ESP charges are read, but have not yet been checked against a real file.
- The plugin API is "v1 (provisional)": it may change before 1.0.
- MACE needs its own environment (**Window › Tools Setup…**, about 6 GB) and runs on an NVIDIA GPU or, slowly, on
  the CPU.

## 7. Uninstall

**Settings › Apps › Installed apps › MolForge › Uninstall.** This removes the program and its PATH entry. Your
projects are never removed. To remove MolForge's settings and downloaded tools too, delete `%USERPROFILE%\.molforge`
and `%LOCALAPPDATA%\MolForge\tools`.
