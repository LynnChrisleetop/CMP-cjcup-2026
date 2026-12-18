# TL1A CPU-prepared pilot
Not submitted. Requires a compatible installed BindCraft environment and complete AF2 weights.
Run: BC_SOURCE=/path/to/locked/BindCraft BC_PYTHON=/path/to/env/bin/python BC_PARAMS=/path/to/params BC_OUTPUT=/trisol/output/new-run bash run.sh
Hard limit: 2 design-loop attempts, 2-hour wall clock. Accepted-design goal: 1.
Inputs retain the original 2RE9 A/B/C coordinates and author numbering 17-180.
Hotspots A35-A39 are an exploratory hypothesis, not a validated biological epitope.
The wrapper does not change upstream source on disk. It verifies the entrypoint hash and injects the hard attempt cap in memory.
An exit code of zero or reaching the attempt cap does not mean an accepted binder exists; inspect design outputs.
This bundle is a new local artifact; it is NOT the previously uploaded dataset version 1.
