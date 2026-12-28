"""Project state that survives closing MolForge (Phase 1.5): molecule, box, typing result, protocol, runs.

Everything is reconstructed from files in the project (ADR-0005), never from a hidden model:

======================================  ===========================================================
file                                    role on reopen
======================================  ===========================================================
``structures/<name>.cjson``             the working molecule: coordinates, uids, GAFF types, charges,
                                        type tables with provenance, and the typing result (issues)
``system/system.cjson``                 the packed box (structure of record for ``data.<name>``)
``protocol/in.<name>``                  parsed back into stages (canonical; hand edits respected)
``.molforge/session.json``              which of the above are active + box packing inputs (UI state)
``.molforge/generated.json``            SHA-256 of every derived file MolForge wrote (hand-edit check)
``.molforge/jobs.sqlite``               run history (jobs left running by a dead session -> interrupted)
======================================  ===========================================================
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path

from .ff.gaff import Issue, TypingResult
from .io import atomic
from .io.cjson import read_cjson, write_cjson
from .model.system import System
from .project import Project
from .protocol.script import Protocol, Settings

SESSION = (".molforge", "session.json")
GENERATED = (".molforge", "generated.json")
BOX_FILE = ("system", "system.cjson")


# --------------------------------------------------------------------------- typing result <-> dict
def typing_to_dict(r: TypingResult) -> dict:
    return {"issues": [{"severity": i.severity, "message": i.message, "where": i.where, "fix": i.fix} for i in r.issues],
            "analog_terms": list(r.analog_terms), "equivalent_terms": list(r.equivalent_terms),
            "refit_terms": list(r.refit_terms), "dropped_terms": list(r.dropped_terms)}


def typing_from_dict(s: System, d: dict) -> TypingResult:
    return TypingResult(s, [Issue(**i) for i in d.get("issues", [])], list(d.get("analog_terms", [])),
                        list(d.get("equivalent_terms", [])), list(d.get("refit_terms", [])),
                        dropped_terms=list(d.get("dropped_terms", [])))


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _rel(project: Project, p: Path | None) -> str | None:
    return None if p is None else Path(p).resolve().relative_to(project.root.resolve()).as_posix()


# --------------------------------------------------------------------------- save
KEEP = object()   # sentinel: leave the stored typing result as it is


def save(project: Project, molecule: System | None = None, box: System | None = None, box_info: dict | None = None,
         typing: TypingResult | None | object = KEEP) -> dict:
    """Persist the working state. Cheap enough to call after every structural change.

    ``typing``: a TypingResult stores it with the molecule, ``None`` clears it (e.g. after undo), and
    the default ``KEEP`` leaves whatever the molecule's metadata already holds.
    """
    sess = _read_json(project.path(*SESSION))
    if molecule is not None:
        m = molecule
        if isinstance(typing, TypingResult):
            m.meta["typing_result"] = typing_to_dict(typing)
        elif typing is None:
            m.meta.pop("typing_result", None)
        mp = write_cjson(m, project.path("structures", f"{m.name}.cjson"))
        sess["molecule"] = _rel(project, mp)
    else:
        sess.pop("molecule", None)
    bp = project.path(*BOX_FILE)
    if box is not None:
        write_cjson(box, bp)
        sess["box"] = _rel(project, bp)
        sess["box_info"] = box_info or {}
    else:
        sess.pop("box", None)
        sess.pop("box_info", None)
    _write_json(project.path(*SESSION), sess)
    return sess


def set_protocol(project: Project, protocol_path: Path) -> None:
    sess = _read_json(project.path(*SESSION))
    sess["protocol"] = _rel(project, protocol_path)
    _write_json(project.path(*SESSION), sess)


def clear_protocol(project: Project) -> None:
    """The system has no protocol (it was deleted): reopening must not pick another protocol file."""
    sess = _read_json(project.path(*SESSION))
    sess.pop("protocol", None)
    _write_json(project.path(*SESSION), sess)


def record_generated(project: Project, paths: list[Path]) -> None:
    gen = _read_json(project.path(*GENERATED))
    for p in paths:
        gen[_rel(project, p)] = _sha(Path(p))
    _write_json(project.path(*GENERATED), gen)


def modified_derived(project: Project) -> list[str]:
    """Derived files whose bytes differ from what MolForge last wrote (ADR-0005 hand-edit policy)."""
    out = []
    for rel, sha in _read_json(project.path(*GENERATED)).items():
        p = project.path(rel)
        if p.exists() and _sha(p) != sha:
            out.append(rel)
    return sorted(out)


# --------------------------------------------------------------------------- load
@dataclass
class ProjectState:
    molecule: System | None = None
    typing: TypingResult | None = None
    box: System | None = None
    box_info: dict = field(default_factory=dict)
    protocol: Protocol | None = None
    files: object | None = None           # workflow.ProjectFiles
    last_job_dir: Path | None = None
    interrupted: list[str] = field(default_factory=list)
    modified: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    damaged: list[str] = field(default_factory=list)      # saved structures that could not be read (damaged_ok)


class DamagedProjectFile(ValueError):
    """A saved structure of the project cannot be read: the message names the file."""


def _read_structure(project: Project, rel: str, st: ProjectState, damaged_ok: bool) -> System | None:
    try:
        return read_cjson(project.path(rel))
    except (ValueError, OSError) as e:
        text = f"{rel} cannot be read ({e}). The project's git history may hold an earlier copy"
        if not damaged_ok:
            raise DamagedProjectFile(text) from e
        st.damaged.append(text)
        return None


def load(project: Project, damaged_ok: bool = False) -> ProjectState:
    """The project's saved state. A structure file that cannot be read raises :class:`DamagedProjectFile`;
    ``damaged_ok`` (the window) lists it in ``damaged`` and restores the rest, leaving the file as it is."""
    from .workflow import ProjectFiles, protocol_ctx  # workflow imports heavy tooling; keep it lazy

    st = ProjectState()
    sess = _read_json(project.path(*SESSION))
    mol_rel = sess.get("molecule") or _only(project, "structures", "*.cjson")
    if mol_rel and project.path(mol_rel).exists():
        st.molecule = _read_structure(project, mol_rel, st, damaged_ok)
    if st.molecule is not None:
        tr = st.molecule.meta.get("typing_result")
        if tr is not None:
            st.typing = typing_from_dict(st.molecule, tr)
        st.notes.append(f"molecule {st.molecule.name} ({st.molecule.n_atoms} atoms) from {mol_rel}")
    box_rel = sess.get("box") or ("/".join(BOX_FILE) if project.path(*BOX_FILE).exists() else None)
    if box_rel and project.path(box_rel).exists():
        st.box = _read_structure(project, box_rel, st, damaged_ok)
    if st.box is not None:
        st.box_info = sess.get("box_info", {})
        st.notes.append(f"box {st.box.n_atoms} atoms from {box_rel}")
    prot_rel = sess.get("protocol") or _only(project, "protocol", "in.*")
    if prot_rel and project.path(prot_rel).exists():
        pf = project.path(prot_rel)
        ctx = protocol_ctx(st.box) if st.box is not None and len(st.box.types["atom"]) else {}
        st.protocol = Protocol.from_script(pf.read_text(encoding="utf-8"), ctx)
        if isinstance(st.protocol.settings, Settings):
            s = st.protocol.settings
            st.files = ProjectFiles(project.path("system", s.data_file), project.path("forcefield", s.params_file), pf,
                                    project.path("structures", f"{st.molecule.name}.mol") if st.molecule else pf)
            missing = [f for f in (st.files.data, st.files.params) if not f.exists()]
            if missing:
                st.notes.append("protocol refers to missing files: " + ", ".join(_rel(project, f) for f in missing))
                st.files = None
        else:
            st.notes.append(f"{prot_rel}: settings block edited beyond recognition; Run Locally needs it restored")
        st.notes.append(f"protocol {prot_rel}: {len(st.protocol.stages())} stages")
    st.interrupted = project.recover_interrupted()
    for row in project.jobs():
        d = project.job_dir(row)
        if row["status"] == "completed" and (d / "log.lammps").exists():
            st.last_job_dir = d
            break
    st.modified = modified_derived(project)
    return st


# --------------------------------------------------------------------------- helpers
def _only(project: Project, folder: str, pattern: str) -> str | None:
    c = sorted(project.path(folder).glob(pattern))
    return _rel(project, c[0]) if len(c) == 1 else None


def _read_json(p: Path) -> dict:
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
    except (FileNotFoundError, ValueError):          # ValueError: cut short, or not text at all
        return {}
    return d if isinstance(d, dict) else {}


def _write_json(p: Path, d: dict) -> None:
    atomic.write_text(p, json.dumps(d, indent=1, sort_keys=True) + "\n")
