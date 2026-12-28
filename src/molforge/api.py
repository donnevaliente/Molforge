"""MolForge's plugin API, ``v1 (provisional)``: the one module a plugin imports (ADR-0012, ADR-0027).

During 0.x the API is provisional: it may still change, and a change is named in the CHANGELOG. It is frozen at
MolForge 1.0.0 (ADR-0036): every name here, and on each class the members ``core.plugins.contract.PROMISED`` lists,
keep their names, signatures, meaning and units until 2.0. A promised member is deprecated before it goes
(``MolForgeDeprecationWarning``) and removed only at 2.0. Other public members of these classes are reachable but not
promised; the API reference marks them.

A plugin class declares the API version it was written for, ``molforge_api = "1.0"`` (a version ``"1.N"`` means
``">=1.N,<2"``; or a specifier such as ``">=1,<2"``), and derives from one of the base classes below. A package
lists its classes under the entry-point group of their kind; a single file in the drop-in folder lists them in
``PLUGINS``. Either way MolForge shows the plugin's name and path, and runs nothing until the user enables it.

========================  ====================  =======================================================================
group                     base class            what to implement
========================  ====================  =======================================================================
``molforge.stages``       ``Stage``             ``kind``, ``title``, ``schema`` {name: (default, unit, help)}, ``body(ctx)``
``molforge.modifiers``    ``Modifier``          a dataclass; ``title``, ``group``, ``kind`` ("frame" or "trajectory");
                                                ``evaluate(frame, ctx)`` or ``compute(pipeline, index, progress, cancel)``
``molforge.io``           ``StructureReader``   ``name``, ``description``, ``extensions``, ``read(path)`` -> [``StructureRecord``]
                          ``StructureWriter``   ``name``, ``description``, ``extensions``, ``write(system, path)``
                          ``TrajectoryReader``  ``extensions`` or ``detect(path)``, ``timesteps``, ``frame(k)`` -> ``DumpFrame``
``molforge.backends``     ``Backend``           a batch scheduler: ``name``, ``label``, ``template``, submit and status
``molforge.forcefields``  ``ForceFieldPlugin``  a force field (ADR-0022)
========================  ====================  =======================================================================

The example package ``examples/molforge-example-plugin`` has one plugin of each new kind.
"""
from __future__ import annotations

from .core.analysis.pipeline.frame import Bonds, Frame, Table
from .core.analysis.pipeline.pipeline import Cancelled, Context, Modifier, Pipeline
from .core.ff.plugins.base import Combination, Conventions, ForceFieldPlugin, Source
from .core.io.formats import StructureReader, StructureRecord, StructureWriter, TrajectoryReader
from .core.io.lammps_dump import DumpFrame
from .core.model.system import Cell, Provenance, System, TypeRow, TypeTable
from .core.plugins import (
    API_LABEL,
    API_STATUS,
    API_VERSION,
    GROUPS,
    MolForgeDeprecationWarning,
    PluginError,
    api_compatible,
)
from .core.plugins import register_class as register
from .core.protocol.stages import Schema, Stage
from .core.protocol.stages import lmp as lammps_value
from .core.remote.scheduler import Backend, Resources, walltime

__all__ = [
    "API_LABEL", "API_STATUS", "API_VERSION", "GROUPS", "Backend", "Bonds", "Cancelled", "Cell", "Combination",
    "Context", "Conventions", "DumpFrame", "ForceFieldPlugin", "Frame", "Modifier", "MolForgeDeprecationWarning",
    "Pipeline", "PluginError", "Provenance", "Resources", "Schema", "Source", "Stage", "StructureReader",
    "StructureRecord", "StructureWriter", "System", "Table", "TrajectoryReader", "TypeRow", "TypeTable",
    "api_compatible", "lammps_value", "register", "walltime",
]
