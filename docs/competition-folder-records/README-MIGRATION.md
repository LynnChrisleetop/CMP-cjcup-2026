# Competition migration completed

Source: root@yrdb1465843.bohrium.tech
Destination: /pyg-vepfs/public/qlw/bohrium-competitions-20261116
Completed: 2026-11-16 (Asia/Shanghai)

## Included source roots
- /personal/DPcompetition (poreva-open-2026, changjiang-cup-2026, shared reports)
- /opt/BindCraft
- /opt/bindcraft-env
- /opt/poreva
- /opt/poreva-cpu-cache
- /root/.cache/changjiang-cup-2026

Original directory hierarchy is preserved below this destination root. Both projects, their existing outputs, weights, installation packages, environments and image/build archives within these roots were copied. Source files were retained. No GitHub push or GPU computation was performed.

## Verification
All transfers exited successfully. SHA-256 verified 138134 regular files, 63578537554 logical bytes (about 63.6 GB). All 4941 source symlink strings matched before intentional rebasing. Missing: 0. Content/link mismatches: 0.

Reports: migration/verification.json and migration/transfer-results.json.
Source manifest: opt/competition-migration-20261116/evidence/source-manifest.jsonl.

After verification, 15 absolute project symlinks were rebased to relative paths within this backup. All 15 targets exist. Original and replacement link targets: migration/symlink-rebase.json. Regular file contents were not changed.

## Limits and usage
Project locations:
- personal/DPcompetition/poreva-open-2026
- personal/DPcompetition/changjiang-cup-2026

Copied environments are backups, not a claim of runtime portability: some scripts or binaries retain original absolute installation prefixes. Existing OpenFold3 environments were not modified. Image filesystem links inside archived container storage were preserved as-is.

The source already had an external OpenCL link under root/.cache/changjiang-cup-2026/bindcraft-env/etc/OpenCL/vendors/ocl-icd-system pointing to /etc/OpenCL/vendors; it is retained as-is.

Trisol job 2122004547021836288 checkpoint-9000 was not available as local source data and is NOT included. Previously downloaded local outputs within the projects are included. Global SSH/login configuration was not separately copied; this is a backup of the six roots above, not a whole-machine image or a credential-sanitized publication bundle.

## Transfer authorization
The task-specific read-only SSH authorization on the source was removed, and the generated destination private/public key pair deleted. Existing SSH keys were not copied or removed. See migration/authorization-cleanup.json.

## Subsequent CPU compatibility maintenance
2026-11-16: 78 Python entrypoint shebangs in copied environments were repaired on OpenFold3, with backups and validation recorded in compatibility-openfold3-20261116/. The migration SHA report describes the pre-repair snapshot. Original host environments were not modified.

Additional maintenance: relocatable activation scripts and environment-local SSL certificate hooks added; conditional minimal GPU validation recorded in compatibility-openfold3-20261116/README.md. Original migration hashes precede these documented changes.

## Checkpoint recovery update (2026-11-16)
Previously unavailable checkpoint-9000 has now been recovered separately under /pyg-vepfs/public/qlw/poreva-trial02-recovery-20261116/recheck-145510Z/checkpoint-9000/. Earlier statements about its absence describe the original migration snapshot. See personal/DPcompetition/poreva-open-2026/reports/progress-20261116-checkpoint9000.md for the execution and artifact audit.
