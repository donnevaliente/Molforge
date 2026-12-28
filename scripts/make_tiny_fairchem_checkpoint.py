"""A tiny fairchem checkpoint with random weights, for MolForge's tests of the fairchem kind (ADR-0050 step A2).

Run it in the fairchem environment (``tools.fairchem()``), never in MolForge's own Python:

    tools/.pixi/envs/fairchem/python.exe -I scripts/make_tiny_fairchem_checkpoint.py OUT.pt

The model is a two-layer UMA-type network (fairchem's eSCNMD backbone with dataset-specific energy heads; 16 channels,
lmax 2, 6 Å cutoff), built and saved untrained. Its configuration follows fairchem-core's own test configuration
(packages/fairchem-core/tests/units/mlip_unit: backbone/K2L2.yaml and tasks/oc20_omol_conserving.yaml at
fairchem_core-2.27.0, MIT licence), with two datasets shaped like UMA's: ``omol`` with energy and forces only, and
``omat`` with energy, forces and stress. Its numbers mean nothing; it lets the tests load a checkpoint, read its tasks
and run it without UMA's gated weights.
"""
from __future__ import annotations

import copy
import sys

import hydra
import torch
from fairchem.core.units.mlip_unit.api.inference import MLIPInferenceCheckpoint

BACKBONE = {
    "model": "fairchem.core.models.uma.escn_moe.eSCNMDMoeBackbone", "moe_dropout": 0.0, "moe_layer_type": "pytorch",
    "num_experts": 0, "use_global_embedding": False, "use_composition_embedding": True, "max_num_elements": 100,
    "sphere_channels": 16, "lmax": 2, "mmax": 2, "otf_graph": True, "max_neighbors": 20, "use_pbc": True,
    "use_pbc_single": True, "cutoff": 6.0, "edge_channels": 16, "distance_function": "gaussian",
    "num_distance_basis": 64, "regress_forces": True, "regress_stress": True, "direct_forces": False,
    "num_layers": 2, "hidden_channels": 16, "norm_type": "rms_norm_sh", "act_type": "gate", "ff_type": "spectral",
    "dataset_list": ["omat", "omol"], "radius_pbc_version": 2,
}
MODEL = {
    "_target_": "fairchem.core.models.base.HydraModel", "model_id": "molforge-tiny-test", "backbone": BACKBONE,
    "heads": {"energyandforcehead": {"module": "fairchem.core.models.uma.escn_moe.DatasetSpecificMoEWrapper",
                                     "head_cls": "fairchem.core.models.uma.escn_md.MLP_EFS_Head",
                                     "head_kwargs": {"wrap_property": False}, "dataset_names": ["omat", "omol"]}},
    "pass_through_head_outputs": True, "supports_single_atoms": True,
}


def _task(dataset: str, prop: str) -> dict:
    level, dim = {"energy": ("system", [1]), "forces": ("atom", [3]), "stress": ("system", [1, 9])}[prop]
    loss = {"energy": "fairchem.core.modules.loss.PerAtomMAELoss", "forces": "fairchem.core.modules.loss.L2NormLoss",
            "stress": "fairchem.core.modules.loss.MAELoss"}[prop]
    t = {"_target_": "fairchem.core.units.mlip_unit.mlip_unit.Task", "name": f"{dataset}_{prop}", "level": level,
         "property": prop,
         "loss_fn": {"_target_": "fairchem.core.modules.loss.DDPMTLoss", "loss_fn": {"_target_": loss},
                     "coefficient": 1},
         "out_spec": {"dim": dim, "dtype": "float32"},
         "normalizer": {"_target_": "fairchem.core.modules.normalization.normalizer.Normalizer", "mean": 0.0,
                        "rmsd": 1.0},
         "datasets": [dataset]}
    if prop == "forces":
        t.update(train_on_free_atoms=True, eval_on_free_atoms=True)
        t["loss_fn"]["reduction"] = "per_structure"
    if prop == "stress":
        t["loss_fn"]["reduction"] = "mean"
    return t


TASKS = [_task("omol", "energy"), _task("omol", "forces"),
         _task("omat", "energy"), _task("omat", "forces"), _task("omat", "stress")]


def main(out: str) -> None:
    torch.manual_seed(20261219)
    model = hydra.utils.instantiate(copy.deepcopy(MODEL))
    ema = torch.optim.swa_utils.AveragedModel(model)
    torch.save(MLIPInferenceCheckpoint(model_config=copy.deepcopy(MODEL), model_state_dict=model.state_dict(),
                                       ema_state_dict=ema.state_dict(), tasks_config=copy.deepcopy(TASKS)), out)
    print(out)


if __name__ == "__main__":
    main(sys.argv[1])
