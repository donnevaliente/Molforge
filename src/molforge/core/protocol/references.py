"""Reference values a project's property analysis compares against, each with its source (ADR-0023 §5).

Stored in ``system/references.json`` of the project. Keys used by the analysis:

* ``rubbery_modulus``: ``{"E_prime_MPa", "T_K", "source"}``, the independent modulus for a step-strain plateau
  (G = E'/3, scaled with T);
* ``arrhenius``: ``{"tau_ref_s", "T_ref_K", "Ea_kJ_mol", "range_K": [lo, hi], "source"}``, for the time mapping;
* ``tg``: ``{"Tg_K", "source"}``, the temperature gate of relaxation protocols when no Tg scan has run;
* ``youngs_modulus``: ``{"E_GPa", "T_K", "source"}`` (optionally ``"strain_rate_per_s"``), the signal of the tensile
  test's and the elastic constants' feasibility check (ADR-0029);
* ``work_of_adhesion``: ``{"W_mJ_m2", "T_K", "source"}``, and ``interfacial_shear_strength``: ``{"IFSS_MPa", "T_K",
  "source"}`` (optionally ``"velocity_m_s"``), the signals of the interface protocols' feasibility checks (ADR-0030).
* ``thermal_expansion``: ``{"alpha_L_ppm_K", "T_range_K", "source"}``, and ``cohesive_energy_density``: ``{"T_K",
  "source"}`` with ``"CED_J_cm3"`` or ``"delta_MPa05"`` (ADR-0031).
* ``yield_stress``: ``{"yield_MPa", "T_K", "source"}`` (optionally ``"strain_rate_per_s"``), the yield the creep
  protocol's stress fractions are taken of when the project has no tensile test (ADR-0040).
* ``self_diffusion``: ``{"D_1e9_m2_s", "T_K", "source"}`` (optionally ``"D_u"``), and ``viscosity``: ``{"eta_mPa_s",
  "T_K", "source"}`` (optionally ``"eta_u"``), the transport modules' comparisons (ADR-0033), and
  ``ionic_conductivity``: ``{"sigma_mS_cm", "T_K", "source"}`` (optionally ``"sigma_u"``, ADR-0051).
* ``reaxff_pyrolysis``: ``{"Ea_kJ_mol", "source"}``, the activation energy of the first degradation stage (ADR-0052).
* ``liquid``: ``{"name", "T_K", "source"}`` with ``"density_g_cm3"`` or ``"dhvap_kJ_mol"`` (optionally ``"density_u"``,
  ``"dhvap_u"``, ``"dhvap_T_K"`` when ΔHvap was measured at another temperature, and ``"density_source"`` /
  ``"dhvap_source"`` when the two come from different sources), liquid validation's comparison for a liquid that
  is not one of the benchmark's (ADR-0028 §7).

A value without a source is refused: every number the analysis compares against must say where it came from.
"""
from __future__ import annotations

import json

REQUIRED = {"rubbery_modulus": ("E_prime_MPa", "T_K"), "arrhenius": ("tau_ref_s", "T_ref_K", "Ea_kJ_mol"),
            "youngs_modulus": ("E_GPa", "T_K"),
            "work_of_adhesion": ("W_mJ_m2", "T_K"), "interfacial_shear_strength": ("IFSS_MPa", "T_K"),
            "tg": ("Tg_K",), "yield_stress": ("yield_MPa", "T_K"), "thermal_expansion": ("alpha_L_ppm_K", "T_range_K"),
            "cohesive_energy_density": ("T_K",), "self_diffusion": ("D_1e9_m2_s", "T_K"),
            "viscosity": ("eta_mPa_s", "T_K"), "thermal_conductivity": ("kappa_W_mK", "T_K"),
            "dielectric_constant": ("epsilon", "T_K"), "surface_tension": ("gamma_mN_m", "T_K"),
            "liquid": ("T_K",), "ionic_conductivity": ("sigma_mS_cm", "T_K"),
            "reaxff_pyrolysis": ("Ea_kJ_mol",)}


def _path(project):
    return project.path("system", "references.json")


def load(project) -> dict:
    p = _path(project)
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


def get(project, key: str) -> dict | None:
    return load(project).get(key)


def set(project, key: str, value: dict) -> None:
    if key not in REQUIRED:
        raise KeyError(f"unknown reference {key!r} (known: {sorted(REQUIRED)})")
    missing = [k for k in (*REQUIRED[key], "source") if value.get(k) in (None, "")]
    if key == "cohesive_energy_density" and all(value.get(k) in (None, "") for k in ("CED_J_cm3", "delta_MPa05")):
        missing.append("CED_J_cm3 or delta_MPa05")
    if key == "liquid" and all(value.get(k) in (None, "") for k in ("density_g_cm3", "dhvap_kJ_mol")):
        missing.append("density_g_cm3 or dhvap_kJ_mol")
    if missing:
        raise ValueError(f"reference {key}: missing {', '.join(missing)}; every reference value needs its source")
    d = load(project)
    d[key] = value
    p = _path(project)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(d, indent=1), encoding="utf-8")
