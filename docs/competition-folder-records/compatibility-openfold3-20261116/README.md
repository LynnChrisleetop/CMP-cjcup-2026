# OpenFold3 CPU compatibility check

Host: di-20260810135306-hjzbh. Date: 2026-11-16.
Only migrated files under this backup root were modified. The host's original environments, global PATH and shell startup files were not modified. No packages were installed or upgraded. No design workflow was run.

All three copied Python environments start successfully. SSL and sqlite3 import successfully. NumPy, SciPy, pandas and JAX import successfully; NumPy and JAX arithmetic yielded 45. JAX reported TFRT_CPU_0. CUDA_VISIBLE_DEVICES was empty and JAX_PLATFORMS=cpu during probes. All three pip dependency checks passed. PyTorch is absent in all three environments and was not installed.

78 Python console-script shebangs in the migrated environments were corrected from stale source prefixes to their current absolute environment paths. Each original script is backed up under entrypoint-backups. All three bin/pip --version commands now succeed. See entrypoint-repairs.json and entrypoint-validation.json.

The 15 project links repaired during migration still resolve. Python dynamic-library results are in dynamic-library-check.json. Raw CPU probe results are in initial-probe.json.

Scope: basic interpreter, general numeric libraries, Python executable linking, package metadata and migrated project links. This is NOT a validation of target-specific design pipelines, scientific output correctness, GPU/CUDA compatibility, or every package's data-path configuration. Original conda activation metadata and embedded build prefixes have not been globally rewritten. Use explicit migrated interpreter paths for these CPU checks rather than sourcing old activation scripts.

Migration hash report records the pre-repair snapshot. The 78 deliberate script modifications are separately recorded; it is no longer correct to claim the working copy is byte-identical to the original snapshot.

## Activation, runtime data paths and minimal GPU check

Added missing relocatable conda-pack activate/deactivate scripts to poreva-cpu and changjiang by reusing the migrated runtime scripts. All three were tested in fresh bash subprocesses: activation selects the migrated Python and deactivation succeeds. Original host shell startup files and environments were untouched.

Fixed OpenSSL certificate lookup through environment-local activation/deactivation hooks. Each environment loads 118 CA certificates from its migrated ssl/cacert.pem; deactivation restores the prior SSL_CERT_FILE setting. Python sysconfig runtime directories and matplotlib mpl-data resolve within the migrated environment. No absolute .pth entries were found. See activation-results.json, runtime-data-paths.json and certificate-fix-results.json.

GPU: A100-SXM4-80GB, driver 535.129.03. Tested only synthetic 64x64 JAX matrix multiplication, with GPU preallocation disabled. No model weights or biological design pipeline loaded. poreva-runtime and changjiang pass at explicit HIGHEST matrix multiplication precision, max absolute error 3.814697265625e-06 versus NumPy. Initial device initialization+execution took about 0.57 and 0.80 seconds, respectively; these are not benchmark timings. The CPU cache environment cannot initialize CUDA and is retained for CPU use.

Important unresolved limitation: default-precision multiplication failed the strict numerical test in both GPU environments (max absolute error 0.01548004150390625); changjiang additionally emitted XLA autotuning comparator warnings. The HIGHEST test passes, but no global precision setting or package version was changed to hide the default behavior. This is a conditional minimal GPU pass, not full GPU compatibility certification.

Tests and full logs: gpu-smoke.py, gpu-smoke-results.json, gpu-highest-precision-results.json, gpu-default-clean-results.json. No model-specific internal database paths, design configuration or end-to-end scientific workflow were validated or repaired in this maintenance step. Historical build prefixes in package metadata are not globally rewritten.

For isolated shell use, start a subshell, then source the selected copied environment's bin/activate; leave that subshell when done. Avoid activation over an existing OpenFold3 environment in the same shell. The checks above used fresh subprocesses.
