# QM output fixtures

- `g16_dvb_gopt.out.gz`, `g16_dvb_ir.out.gz`: Gaussian 16 outputs (divinylbenzene, B3LYP/STO-3G; an optimisation and
  a frequency job) from cclib's test data (`data/Gaussian/basicGaussian16`, BSD-3-Clause, `LICENSE.cclib`),
  gzipped. Real program output: the Gaussian reader is checked against them (tests/test_qm.py).
- ORCA outputs are made by the tests themselves with this PC's ORCA (marked `orca`).
