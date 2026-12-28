"""The potential library (ADR-0017): ``~/.molforge/potentials/<sha256>/`` holds a potential's files and
``potential.toml``. The sha256 is the potential's identity: of its one file, or of its files' names and hashes.

Foundation models (ADR-0022 §5, user 2026-11-24) are download-on-request entries of ``CATALOG``, each with its source
URL, its pin and its licence. An entry whose licence restricts use (the Academic Software Licence) is downloaded only
after the user accepts it (``accept=True``); the acceptance and its date are recorded in ``potential.toml`` and in every
run that uses it.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import os
import shutil
import tomllib
from dataclasses import asdict, dataclass, field
from pathlib import Path

from ..tools import https_context
from .kinds import KINDS, PotentialError, guess_kind

ASL = ("Academic Software Licence (ASL): 'free to use them for academic purpose, but not for commercial purposes' "
       "(github.com/gabor1/ASL)")
MIT = "MIT"


def home() -> Path:
    from ..remote.profile import molforge_home
    return Path(os.environ.get("MOLFORGE_POTENTIAL_DIR") or molforge_home() / "potentials")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_blob_sha1(p: Path) -> str:
    """Git's hash of a file's content (``sha1("blob <size>\\0" + content)``): how a file in a repository is pinned."""
    raw = Path(p).read_bytes()
    return hashlib.sha1(b"blob %d\0" % len(raw) + raw).hexdigest()


@dataclass
class Potential:
    sha256: str
    kind: str
    name: str
    files: dict[str, str]                      # role -> file name inside the potential's folder
    elements: list[str]
    units: str | None = None
    cutoff: float | None = None
    source: str = ""                           # URL or "imported from <path>"
    citation: str = ""
    licence: str = "not stated"
    licence_accepted: str = ""                 # ISO date the user accepted a restricting licence
    restricted: bool = False                   # the licence restricts use (non-commercial)
    notes: list[str] = field(default_factory=list)
    extra: dict = field(default_factory=dict)
    file_sha256: dict[str, str] = field(default_factory=dict)
    added: str = ""

    @property
    def folder(self) -> Path:
        return home() / self.sha256

    def path(self, role: str) -> Path:
        return self.folder / self.files[role]

    @property
    def kind_obj(self):
        return KINDS[self.kind]

    def label(self) -> str:
        els = ", ".join(self.elements) if len(self.elements) <= 8 else f"{len(self.elements)} elements"
        return f"{self.name} ({self.kind_obj.title}; {els}; {self.sha256[:12]})"

    def save(self) -> Path:
        import tomli_w  # only when writing (the cluster's NCMC environment does not have it)
        d = {k: v for k, v in asdict(self).items() if v not in (None, "", [], {})}
        p = self.folder / "potential.toml"
        p.write_text("# MolForge potential record (ADR-0017)\n" + tomli_w.dumps(d), encoding="utf-8", newline="\n")
        return p


def _identity(files: dict[str, Path]) -> tuple[str, dict[str, str]]:
    shas = {role: sha256_file(p) for role, p in files.items()}
    if len(files) == 1:
        return next(iter(shas.values())), shas
    h = hashlib.sha256("\n".join(f"{files[r].name} {shas[r]}" for r in sorted(files)).encode())
    return h.hexdigest(), shas


def add(paths, kind: str | None = None, *, name: str = "", source: str = "", citation: str = "",
        licence: str = "not stated", restricted: bool = False, accept: bool = False, units: str | None = None,
        options: dict | None = None, trust: bool = False, trusted_why: str = "") -> Potential:
    """Copy a potential's files into the library (once: the same files give the same sha256) with what their format
    declares. ``units`` overrides a format that does not state them. A ``restricted`` licence needs ``accept``.
    ``options``: what a format leaves to the user (MEAM's ``entries``).

    A kind whose files run code when loaded (MACE, fairchem: ADR-0056 A2) needs each file on the person's trusted
    list before it is even inspected: ``trust`` (the person said yes) adds it, ``trusted_why`` records a file MolForge
    vouches for itself (a pinned catalogue download, a model it trained); otherwise
    :class:`molforge.core.trust.Untrusted` is raised."""
    paths = [Path(p) for p in (paths if isinstance(paths, (list, tuple)) else [paths])]
    for p in paths:
        if not p.is_file():
            raise PotentialError(f"no file {p}")
    if restricted and not accept:
        raise PotentialError(f"{name or paths[0].name}: its licence restricts use. Read it and accept it first: {licence}")
    k = KINDS[kind] if kind else guess_kind(paths)
    files = k.classify(paths)
    if k.runs_code:
        from .. import trust as _trust
        for p in files.values():
            h = sha256_file(p)
            if trusted_why:
                _trust.add("model", h, p, trusted_why)
            else:
                _trust.require("model", p, h, trust=trust)
    info = k.inspect(files, options)
    sha, shas = _identity(files)
    if options:                               # the same files used differently are a different potential
        sha = hashlib.sha256(f"{sha} {sorted(options.items())}".encode()).hexdigest()
    pot = Potential(sha, k.name, name or k.default_name(files) or _stem(paths[0]), {r: p.name for r, p in files.items()}, info.elements,
                    units or info.units, info.cutoff, source or f"imported from {paths[0].parent}",
                    citation or info.citation, licence, _dt.date.today().isoformat() if restricted else "",
                    restricted, info.notes + ([f"contributor: {info.contributor}"] if info.contributor else [])
                    + ([f"file date: {info.date}"] if info.date else []), info.extra, shas,
                    _dt.datetime.now().isoformat(timespec="seconds"))
    pot.folder.mkdir(parents=True, exist_ok=True)
    for role, p in files.items():
        dst = pot.folder / p.name
        if not dst.exists():
            shutil.copy2(p, dst)
    old = get(sha, missing_ok=True)
    if old is not None:                       # already in the library: keep its record (and acceptance)
        return old
    pot.save()
    return pot


_SUFFIXES = (".eam.alloy", ".eam.fs", ".eam", ".snapcoeff", ".snapparam", ".yace", ".ace", ".tersoff", ".meam",
             ".mliap.model", ".mliap.descriptor", ".mliap", ".model", ".pod", ".uf3", ".rann", ".table", ".sw",
             ".vashishta")


def _stem(p: Path) -> str:
    n = p.name
    for s in _SUFFIXES:
        if n.lower().endswith(s):
            return n[: -len(s)]
    return p.stem


def get(sha: str, missing_ok: bool = False) -> Potential | None:
    hits = [p for p in home().glob(f"{sha}*") if (p / "potential.toml").is_file()] if home().is_dir() else []
    if len(hits) != 1:
        if missing_ok:
            return None
        raise PotentialError(f"no potential {sha} in the library" if not hits else f"{sha} is ambiguous")
    d = tomllib.loads((hits[0] / "potential.toml").read_text(encoding="utf-8"))
    return Potential(**d)


def set_citation(sha: str, citation: str) -> Potential:
    """Change what a potential's runs cite (free text, as its source asks): an import often has none. Runs already
    made keep the record they were made with; the next assignment of the potential carries the new one."""
    pot = get(sha)
    pot.citation = citation.strip()
    pot.save()
    return pot


def list_all() -> list[Potential]:
    if not home().is_dir():
        return []
    out = []
    for p in sorted(home().iterdir()):
        if (p / "potential.toml").is_file():
            out.append(Potential(**tomllib.loads((p / "potential.toml").read_text(encoding="utf-8"))))
    return out


# ---------------------------------------------------------------------------------------------- foundation models
@dataclass(frozen=True)
class Entry:
    id: str
    name: str
    url: str
    size: int
    licence: str
    restricted: bool
    citation: str
    sha256: str = ""            # the pinned sha256 (GitHub's published digest, or measured here for MIT files)
    git_sha1: str = ""          # or the git blob hash, for a file kept in a repository
    domain: str = ""


MP_CITE = "Batatia et al., A foundation model for atomistic materials chemistry, arXiv:2401.00096 (MACE-MP)"
CATALOG: dict[str, Entry] = {e.id: e for e in (
    Entry("mace-mp-0b3-medium", "MACE-MP-0b3 (medium)",
          "https://github.com/ACEsuit/mace-foundations/releases/download/mace_mp_0b3/mace-mp-0b3-medium.model",
          79472952, MIT, False, MP_CITE,
          sha256="2f2be696351ac9e94fbe01cdfb6f017679acdbd2db7645209ef55fec9826b012",       # measured 2026-11-24
          domain="materials (MPTrj, PBE+U), 89 elements"),
    Entry("mace-mpa-0-medium", "MACE-MPA-0 (medium)",
          "https://github.com/ACEsuit/mace-foundations/releases/download/mace_mpa_0/mace-mpa-0-medium.model",
          79462305, MIT, False, MP_CITE + "; MPA-0: MPTrj + sAlex",
          sha256="75428afe3a1d7d8062e19bcaabd5c433623cabf308242ec9fb493e38604fb638",       # measured 2026-11-24
          domain="materials (MPTrj + sAlex, PBE+U), 89 elements"),
    Entry("mace-omat-0-small", "MACE-OMAT-0 (small)",
          "https://github.com/ACEsuit/mace-foundations/releases/download/mace_omat_0/mace-omat-0-small.model",
          67630500, ASL, True, MP_CITE + "; OMAT-0: OMat24",
          sha256="0abfde07862cf1e93b8b4d03cb702f29ce9c344ff2fc4de2ec0d7166d6c113a5",       # GitHub's digest
          domain="materials (OMat24, PBE+U), 89 elements"),
    Entry("mace-omat-0-medium", "MACE-OMAT-0 (medium)",
          "https://github.com/ACEsuit/mace-foundations/releases/download/mace_omat_0/mace-omat-0-medium.model",
          79463999, ASL, True, MP_CITE + "; OMAT-0: OMat24",
          domain="materials (OMat24, PBE+U), 89 elements; no published digest: sha256 recorded at first download"),
    Entry("mace-off24-medium", "MACE-OFF24 (medium)",
          "https://raw.githubusercontent.com/ACEsuit/mace-off/91a78c5a9c300d1104700d9352c8bfe449227737/mace_off24/"
          "MACE-OFF24_medium.model", 18375569, ASL, True,
          "Kovács et al., MACE-OFF: Short-Range Transferable Machine Learning Force Fields for Organic Molecules, "
          "J. Am. Chem. Soc. 2025 (MACE-OFF24)",
          git_sha1="413df802546a6effe05b77b589ccb1d8a34b7225", domain="organic molecules (SPICE, wB97M-D3(BJ)), "
          "H C N O F P S Cl Br I"),
)}


def download(entry_id: str, *, accept: bool = False, timeout: float = 600) -> Potential:
    """Download a foundation model into the library after the user has seen its licence (``accept`` for a restricting
    one), check it against its pin, and record it."""
    import tempfile
    import urllib.request
    e = CATALOG[entry_id]
    if e.restricted and not accept:
        raise PotentialError(f"{e.name} is downloaded only after you accept its licence: {e.licence}")
    tmp = Path(tempfile.mkdtemp(prefix="molforge_model_")) / Path(e.url.split("?")[0]).name
    with urllib.request.urlopen(e.url, timeout=timeout, context=https_context()) as r, open(tmp, "wb") as f:   # a pinned https URL
        shutil.copyfileobj(r, f, 1 << 20)
    if tmp.stat().st_size != e.size:
        raise PotentialError(f"{e.name}: {tmp.stat().st_size} bytes, not the expected {e.size}")
    sha = sha256_file(tmp)
    if e.sha256 and sha != e.sha256:
        raise PotentialError(f"{e.name}: sha256 {sha}, not the pinned {e.sha256}")
    if e.git_sha1 and git_blob_sha1(tmp) != e.git_sha1:
        raise PotentialError(f"{e.name}: git blob hash {git_blob_sha1(tmp)}, not the pinned {e.git_sha1}")
    pot = add([tmp], "mace", name=e.name, source=e.url, citation=e.citation, licence=e.licence,
              restricted=e.restricted, accept=accept, trusted_why=_catalogue_why(e))
    if not (e.sha256 or e.git_sha1):
        pot.notes = [*pot.notes, f"sha256 {sha} recorded at first download (no published digest)"]
        pot.save()
    shutil.rmtree(tmp.parent, ignore_errors=True)
    return pot


def from_file(entry_id: str, path, *, accept: bool = False) -> Potential:
    """A catalogue entry from a file already downloaded (checked against the same pin)."""
    e = CATALOG[entry_id]
    if e.restricted and not accept:
        raise PotentialError(f"{e.name}: accept its licence first: {e.licence}")
    p = Path(path)
    if e.sha256 and sha256_file(p) != e.sha256:
        raise PotentialError(f"{p.name} is not {e.name} (sha256 differs from the pin)")
    if e.git_sha1 and git_blob_sha1(p) != e.git_sha1:
        raise PotentialError(f"{p.name} is not {e.name} (git blob hash differs from the pin)")
    return add([p], "mace", name=e.name, source=e.url, citation=e.citation, licence=e.licence,
               restricted=e.restricted, accept=accept, trusted_why=_catalogue_why(e))


def _catalogue_why(e: Entry) -> str:
    if e.sha256 or e.git_sha1:
        return f"MolForge catalogue: {e.name}, matches its pinned hash"
    return f"MolForge catalogue: {e.name}, downloaded from its official URL (no published digest)"
