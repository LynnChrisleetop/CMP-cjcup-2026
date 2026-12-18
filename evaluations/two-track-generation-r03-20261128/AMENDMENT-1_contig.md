# AMENDMENT-1 · partial diffusion contig

Smoke at 2026-11-28T04:34Z used `contigmap.contigs=[A1-219/0 D1-85/0]`.
Both ranges were chain-fixed motifs, so the diffusion mask was empty.
RFdiffusion died on the first reverse step:

`ValueError: Invalid shape in axis 0: 0` in `so3_diffuser.reverse_sample_vectorized`.

No design was written. This is a contig bug, not a failed design.

Corrected contig, matching the RFdiffusion partial-diffusion example
(diffused chain as a length, fixed partner as a chain range, same total length as the input):

Second smoke with `[A1-219/0 85-85]` still failed. RFdiffusion places the fixed receptor after the diffused chain, so output indices no longer match input indices when the receptor is first in the file.

Working form, after rewriting the parent so chain D (binder, 85) precedes chain A (receptor, 219):

`[85-85/0 A1-219]`

`partial_T=20`, `T=50` unchanged. Thresholds unchanged.
