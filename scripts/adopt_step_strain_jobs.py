"""Give the six step-strain bundles exported on 2026-11-23 by scripts/vitrimer_step_strain_bundle.py the protocol
record a generic StepStrain export writes, so Fetch / Import Results analyses them and summarises their group.

Their inputs are what StepStrain generates with its default settings and seed 9201
(tests/test_property_protocols.py::test_step_strain_does_what_the_exported_inputs_do). The record says it was adopted.
Run once:  python scripts/adopt_step_strain_jobs.py .demo/vitrimer
"""
from __future__ import annotations

import json
import sys

from molforge.core.home import isolate
from molforge.core.project import Job, Project
from molforge.core.protocol.properties import StepStrain
from molforge.core.workflow import params_charge_method

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

GROUP = "G20261123-142833-82fc"


def main(folder: str) -> None:
    proj = Project.open(folder)
    proto = StepStrain()
    rows = [j for j in proj.jobs() if j.get("group_id") == GROUP]
    assert len(rows) == 6, f"expected the six step-strain jobs of {GROUP}, found {len(rows)}"
    for row in rows:
        prov = json.loads(row["provenance"])
        if prov.get("protocol"):
            print(f"{row['id']}: already has a protocol record")
            continue
        job = row["name"].rsplit("_", 1)[-1]
        assert job in ("off", "on"), row["name"]
        prov["protocol"] = {"id": proto.id, "version": proto.version, "property": proto.property, "job": job,
                            "settings": proto.values(),
                            "charges": params_charge_method((proj.job_dir(row) / "ff.params").read_text(encoding="utf-8")),
                            "adopted": "exported by scripts/vitrimer_step_strain_bundle.py; its inputs equal the "
                                       "generic StepStrain protocol's (tests/test_property_protocols.py)"}
        Job(proj, row["id"], proj.job_dir(row), row["input_hash"]).update(
            row["status"], "protocol record adopted (step_strain " + job + ")", provenance=prov)
        print(f"{row['id']}: step_strain {job}")


if __name__ == "__main__":
    main(sys.argv[1])
