# BoltzGen V6 pilot outcome
Environment and actual L4 generation are validated. Four backbones and four IFold sequences were produced; both stages exited successfully. Approximate generation stage time 507 seconds, inverse-folding stage 23 seconds. Native PyTorch path is used because optional cuEquivariance kernels require incompatible Torch FX symbols. Shared TMPDIR was shortened to fix Unix socket path length.
Generated binders are output chain A; target chains B/C/D correspond to original A/B/C. Exact target sequences and template geometry were checked.
98 aa and 91 aa pass provisional backbone geometry checks. 89 aa and 86 aa have severe backbone clashes and were not sent to OF3.
OF3 with real target MSA and two seeds per sequence did not support either IFold sequence: maximum binder-target chain-pair iPTM is 0.105 for 98 aa and 0.090 for 91 aa. AF2 independent prefilters also fail: interface iPTM 0.174 and 0.170 respectively. No qualified candidate.
IFold outputs contain zero-coordinate unbuilt sidechains; these are excluded from geometric statistics. Full sidechain quality cannot be inferred from these intermediate files.
A controlled sequence ablation is running: raw generated sequence versus four SolubleMPNN alternatives per backbone. Existing binder cysteines and all target residues are held fixed. This tests the inverse-folding choice without changing backbone, target, or acceptance thresholds.

Sequence ablation complete: 0/10 AF2 passes. Maximum interface iPTM 0.189. Stop expanding these backbones. Next pilot: boltzgen-v7-helical80-20261118.
