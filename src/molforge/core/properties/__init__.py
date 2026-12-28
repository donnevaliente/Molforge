"""Property modules (ADR-0028): each owns a property's jobs (its ``PropertyProtocol``), the files they must write,
its analysis and analysis settings, its labels and its report.

``PROPERTIES``: id -> module class. ``module(id)`` gives an instance; ``for_record(record)`` the module of a job's
protocol record (``provenance["protocol"]``), or None for a job of no property.
"""
from __future__ import annotations

from .base import Need, NeedsMissing, PropertyModule, mean_se
from .cohesive_energy import CohesiveEnergyModule
from .creep import CreepModule
from .dielectric import DielectricModule
from .elastic import ElasticModule
from .exchange_rate import ExchangeRateModule
from .gas_transport import GasTransportModule
from .interface import AdhesionModule, InterfacialShearModule
from .liquid import LiquidValidationModule
from .reaxff_pyrolysis import ReaxffPyrolysisModule
from .shape_memory import ShapeMemoryModule
from .sorption import SorptionModule
from .step_strain import StepStrainModule
from .surface_tension import SurfaceTensionModule
from .tensile import TensileModule
from .tg import TgModule
from .thermal_conductivity import ThermalConductivityModule
from .thermal_expansion import ThermalExpansionModule
from .transport import IonicConductivityModule, SelfDiffusionModule, ViscosityModule
from .weld import WeldModule

PROPERTIES: dict[str, type[PropertyModule]] = {c.id: c for c in (TgModule, StepStrainModule, ExchangeRateModule,
                                                                  WeldModule, LiquidValidationModule, TensileModule,
                                                                  ElasticModule, ShapeMemoryModule, AdhesionModule,
                                                                  InterfacialShearModule, ThermalExpansionModule,
                                                                  CohesiveEnergyModule, SelfDiffusionModule,
                                                                  ViscosityModule, ThermalConductivityModule,
                                                                  DielectricModule, SurfaceTensionModule, CreepModule,
                                                                  SorptionModule, GasTransportModule,
                                                                  IonicConductivityModule, ReaxffPyrolysisModule)}

# the ``kind`` a per-job result carries -> the module that made it (results from before ADR-0028 have no ``module``)
_BY_KIND = {"tg": "tg_scan", "step_strain": "step_strain", "exchange_rate": "exchange_rate", "weld": "weld",
            "liquid": "liquid_validation", "tensile": "tensile", "elastic_constants": "elastic_constants",
            "shape_memory": "shape_memory", "adhesion": "adhesion", "interfacial_shear": "interfacial_shear",
            "thermal_expansion": "thermal_expansion", "cohesive_energy": "cohesive_energy",
            "self_diffusion": "self_diffusion", "viscosity": "viscosity",
            "thermal_conductivity": "thermal_conductivity", "dielectric_constant": "dielectric_constant",
            "surface_tension": "surface_tension", "creep": "creep", "sorption": "sorption",
            "gas_transport": "gas_transport", "ionic_conductivity": "ionic_conductivity",
            "reaxff_pyrolysis": "reaxff_pyrolysis"}


def module(pid: str) -> PropertyModule:
    try:
        return PROPERTIES[pid]()
    except KeyError:
        raise KeyError(f"no property module {pid!r}; known: {', '.join(PROPERTIES)}") from None


def for_record(record: dict | None) -> PropertyModule | None:
    pid = (record or {}).get("id")
    return PROPERTIES[pid]() if pid in PROPERTIES else None


def for_result(result: dict) -> PropertyModule | None:
    pid = result.get("module") or _BY_KIND.get(result.get("kind"))
    return PROPERTIES[pid]() if pid in PROPERTIES else None


__all__ = ["PROPERTIES", "Need", "NeedsMissing", "PropertyModule", "mean_se", "module", "for_record", "for_result"]
