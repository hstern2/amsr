# AMSR geometry investigation

Status: active 2026-08-15. This directory is isolated from the frozen training
corpus and audit. The pinned baseline is AMSR commit
`c589f603683d7265a7b610012beeabab12b8fe82`; all 67 frozen-audit SHA-256 checks
still pass. `~/amsr` is unchanged.

The large RMSD outliers are primarily decoder search/selection errors, not
missing torsion tokens or ring-pucker quantization:

| Set | Frozen decoder | 100 starts, local cost | 100 starts, FF energy | 100-start oracle |
|---|---:|---:|---:|---:|
| Representative 400 | 7/400 | 4/400 | 2/400 | 0/400 |
| Worst stress 100 | 97/100 | 65/100 | 30/100 | 8/100 |

`GetConformer(max_confs=100)` often does not run 100 starts: it exits when its
local constraint cost is below 1.0. In the worst 100, 67 stopped early, the
median was 5.5 starts, and 27 used one. The local cost also omits nonbonded/force-
field energy, so it frequently selects a globally wrong fold. At 500 starts the
worst-set oracle falls to 5/100, but a robust source-independent selector remains
to be designed; raw FF-energy selection creates two new representative outliers.

All AMSR-defined rotatable bonds in the worst 100 have dihedral tokens. Ring-only
30° quantization adds 0.088 Å median RMSD and exceeds +0.5 Å in 2/43 ring-bearing
cases. Source-seeded ideal-geometry optimization raises the stress-set failures
from 8/100 after torsion snap to 17/100, identifying a smaller residual problem in
the generic bond/angle/constraint model.

See `out/findings.txt` and `out/decoder_comparison.png`. Experimental decoder code
exists only in this directory's `amsr/` clone and has not been merged.

## Torsion-bin comparison (2026-08-21)

`discretization_audit/` compares 15°, 30°, and 60° bins on the same 20,000
ChEMBL3D conformers and traversal seeds using current AMSR `d77d805`. Median
RMSD is 0.319, 0.377, and 0.537 Å, respectively. See
`discretization_audit/out/rmsd_overlay.png` and its concise README.
