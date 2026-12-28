"""The analysis pipeline (ADR-0011, ADR-0026): a source, a stack of modifiers, results to CSV and figures.

    from molforge.core.analysis.pipeline import DumpSource, Pipeline, ThermoSeries
    pipeline = Pipeline(DumpSource("jobs/x/dump.prod.lammpstrj", data="jobs/x/eq.data"), [ThermoSeries()])
"""
from .frame import Bonds, Cell, Frame, Table
from .modifiers import (
                        MSD,
                        RDF,
                        AssignColor,
                        BondExchange,
                        BondsFromDistances,
                        Clusters,
                        ComputeProperty,
                        Coordination,
                        CrosslinkDensity,
                        FreeVolume,
                        GelPoint,
                        LoopsAndDanglingEnds,
                        Profile,
                        RadiusOfGyration,
                        Select,
                        Species,
                        ThermoSeries,
                        TimeSeries,
)
from .pipeline import MODIFIERS, Cancelled, Context, Modifier, Pipeline, register
from .presets import PRESETS, CoolingScanDensity, PresetError, for_job, preset
from .sources import SOURCES, BondTimeline, DataSource, DumpSource, LogSource, Source, Topology, TopologySource, XYZSource

__all__ = ["PRESETS", "CoolingScanDensity", "PresetError", "for_job", "preset", "MODIFIERS", "MSD", "RDF", "SOURCES", "AssignColor", "BondExchange", "BondsFromDistances", "BondTimeline", "Bonds", "Cancelled",
           "Cell", "Clusters", "ComputeProperty", "Context", "Coordination", "CrosslinkDensity", "DataSource",
           "DumpSource", "Frame", "FreeVolume", "GelPoint", "LogSource", "LoopsAndDanglingEnds", "Modifier", "Pipeline",
           "Profile", "RadiusOfGyration", "Select", "Source", "Species", "Table", "ThermoSeries", "TimeSeries", "Topology",
           "TopologySource", "XYZSource", "register"]
