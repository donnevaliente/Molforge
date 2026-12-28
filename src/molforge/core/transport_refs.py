"""Measured self-diffusion coefficients and shear viscosities of the seven benchmark liquids (ADR-0033 ⚑ e).

The user chose (2026-12-03) that these are collected from the literature, each with its source and temperature, and
**checked by the user before they are used**: an entry is compared against only when ``checked`` is True. Until
then the transport modules use the project's own ``system/references.json`` keys ``self_diffusion``
(``D_1e9_m2_s``, ``T_K``, ``source``) and ``viscosity`` (``eta_mPa_s``, ``T_K``, ``source``).

``REFS[liquid]["D"]`` and ``["eta"]``: lists of ``{"value", "u", "T", "source", "read_at", "checked"}``, D in
1e-9 m²/s, η in mPa·s; the first checked entry is the one used.
"""
from __future__ import annotations

_TML = "NIST TRC ThermoML archive (trc.nist.gov/ThermoML), data file of the article, read 2026-12-03"
_EXP = ("u: the data file's combined expanded uncertainty (95 % level of confidence), as the archive gives it; the "
        "standard uncertainty is about half")
_GONZ = "González, B.; Domínguez, A.; Tojo, J. J. Chem. Eng. Data 2004, 49, 1590-1596 (doi:10.1021/je0342825)"
_CHEN = "Chen, H.-W.; Tu, C.-H. J. Chem. Eng. Data 2005, 50, 1262-1269 (doi:10.1021/je050010l)"
_ALMASI = "Almasi, M.; Nasim, H. J. Chem. Thermodyn. 2015, 89, 1-6 (doi:10.1016/j.jct.2015.04.017)"
_HURLE = ("Hurle, R. L.; Easteal, A. J.; Woolf, L. A. J. Chem. Soc., Faraday Trans. 1 1985, 81, 769-779 "
          "(doi:10.1039/F19858100769)")
_BELL = ("Bellaire, D.; Kiepfer, H.; Münnemann, K.; Hasse, H. J. Chem. Eng. Data 2020, 65, 793-803 "
         "(doi:10.1021/acs.jced.9b01016)")
_UMIN = ("Uminski, T.; Dera, J.; Kupryszewski, G. Acta Phys. Pol. 1965, 28, 17-24, as compiled by Suárez-Iglesias, O. "
         "et al. J. Chem. Eng. Data 2015, 60, 2757-2817 (doi:10.1021/acs.jced.5b00323)")
_READ_ART = "the article itself (PDF supplied by the user), read 2026-12-04"
_READ_SI = ("the Supporting Information of Suárez-Iglesias et al. 2015 (sheet 'tracer numbers'), read 2026-12-04; the "
            "original article not read")


def _eta(value_mPa_s: float, u: float, source: str) -> dict:
    return {"value": value_mPa_s, "u": u, "T": 298.15, "source": source, "read_at": _TML, "u_basis": _EXP,
            "checked": False}


def _D(value: float, u: float | None, T: float, source: str, read_at: str, u_basis: str, method: str) -> dict:
    """D in 1e-9 m²/s at ambient pressure."""
    return {"value": value, "u": u, "T": T, "source": source, "read_at": read_at, "u_basis": u_basis,
            "method": method, "checked": False}


# Collected for the user's check (ADR-0033 ⚑ e): η 2026-12-03, each read in the data file named; D 2026-12-04, from
# the articles the user supplied. None is used until its "checked" is True. Not found (no value entered rather than
# one recalled):
# - D of diethylamine, dimethyl disulfide and benzophenone imine: not in the Suárez-Iglesias et al. 2015 compilation
#   (tracer, NMR or neutron sheets), and no other source found;
# - η of dimethyl disulfide and of benzophenone imine: no measured value found.
REFS: dict[str, dict[str, list[dict]]] = {
    "methanol": {"eta": [_eta(0.545, 0.008, _GONZ)],
                 "D": [_D(2.41, 0.019, 298.2, _HURLE, _READ_ART + "; Table 2, 0.1 MPa",
                          "u: the article's stated uncertainty of its n.m.r. data at atmospheric pressure, 0.8 %",
                          "n.m.r."),
                       _D(2.42, None, 298.2, _HURLE, _READ_ART + "; Table 2, 0.1 MPa",
                          "no uncertainty stated for this point", "high-pressure diaphragm cell, tracer")]},
    "ethanol": {"eta": [_eta(1.082, 0.014, _GONZ), _eta(1.084, 0.009, _CHEN)],
                "D": [_D(1.086, 0.007, 298.2, _HURLE, _READ_ART + "; Table 3, 0.1 MPa",
                         "u: as the article gives it (±)", "14C tracer, glass diaphragm cell"),
                      _D(1.069, 0.021, 298.15, _BELL, _READ_ART + "; Table 2, pure ethanol",
                         "u: the article's expanded uncertainty, 2 % (k = 2)", "PFG n.m.r.")]},
    "acetone": {"eta": [_eta(0.302, 0.003, _CHEN)],
                "D": [_D(4.552, 0.091, 298.15, _BELL, _READ_ART + "; Table 2, pure acetone",
                         "u: the article's expanded uncertainty, 2 % (k = 2)", "PFG n.m.r.")]},
    "ethyl_acetate": {"eta": [_eta(0.426, 0.006, _GONZ)],
                      "D": [_D(2.77, None, 298.16, _UMIN, _READ_SI, "no uncertainty given in the compilation",
                               "14C tracer, open-ended capillary")]},
    "diethylamine": {"eta": [_eta(0.304, 0.008, _ALMASI)]},
}

_PROJECT_KEYS = {"D": ("self_diffusion", "D_1e9_m2_s", "D_u"), "eta": ("viscosity", "eta_mPa_s", "eta_u"),
                 "sigma": ("ionic_conductivity", "sigma_mS_cm", "sigma_u")}


def reference(liquid: str, quantity: str, project=None) -> dict | None:
    """``{"value", "u", "T", "source"}`` for ``quantity`` ("D" or "eta"): the first checked collected entry of
    ``liquid``, else the project's ``references.json`` entry, else None."""
    for e in (REFS.get(liquid) or {}).get(quantity, []):
        if e.get("checked"):
            return {"value": float(e["value"]), "u": e.get("u"), "T": float(e["T"]), "source": e["source"]}
    if project is not None:
        from .protocol import references
        key, field, ufield = _PROJECT_KEYS[quantity]
        r = references.get(project, key)
        if r and r.get("source") and r.get(field) is not None:
            return {"value": float(r[field]), "u": r.get(ufield), "T": float(r["T_K"]), "source": r["source"]}
    return None


def unchecked(liquid: str | None = None) -> list[tuple[str, str, dict]]:
    """Collected entries still waiting for the user's check: (liquid, quantity, entry)."""
    return [(k, q, e) for k, qs in REFS.items() if liquid in (None, k) for q, es in qs.items() for e in es
            if not e.get("checked")]
