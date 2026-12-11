# Torsion discretization audit

This matched experiment compares 15°, 30°, and 60° AMSR torsion bins on a
fixed random sample of 20,000 conformers from the completed 30,000-conformer
ChEMBL3D audit panel. Every condition uses the same source conformer and graph
traversal seed. All three strings are freshly encoded so traversal is matched;
the 30° string is also compared with its saved training-corpus counterpart.

Torsion vocabularies:

- 15°: `<0>`, `<15>`, ... `<345>` (24 symbols)
- 30°: the current 12 AMSR symbols
- 60°: every other current AMSR symbol (6 symbols)

E/Z double-bond stereo continues to use the established `^^` and `__` tokens.

Primary results will be in `out/`: `rmsd_overlay.png`, `rmsd_overlay.txt`,
`summary.json`, `results.csv`, the exact sample metadata, and token copies for
all three resolutions.

## Result

The 20,000-conformer run completed in 34 minutes with no decode errors or graph
mismatches.

| Torsion step | Median RMSD | P95 RMSD | RMSD > 1.2 Å |
|---|---:|---:|---:|
| 15° | 0.319 Å | 0.705 Å | 32 (0.160%) |
| 30° | 0.377 Å | 0.792 Å | 67 (0.335%) |
| 60° | 0.537 Å | 1.053 Å | 487 (2.435%) |

Relative to 30°, 15° improved 12,665 conformers and worsened 6,541; 60°
worsened 14,881. Thus finer bins improve the distribution substantially, but
do not eliminate all large errors.

The freshly written 30° strings differ textually from 18,065 saved strings only
because legal implicit carbon tokens are now omitted. After implicit-carbon
expansion, all 20,000 token streams and all 20,000 RMSDs match the saved audit.
