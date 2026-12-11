#!/usr/bin/env python
"""Conformer benchmark for the AMSR manuscript.

For each 3-D reference structure in data/sdf: encode with torsions, decode,
rebuild a conformer, and record heavy-atom RMSD to the reference (best
alignment over symmetry), the error of each rebuilt torsion against its
encoded 30-degree value, rotatable-bond and ring counts, and time.
One deterministic and N randomized traversals per structure.
"""

import argparse
import csv
import random
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Lipinski, rdMolAlign

import amsr
from amsr.conf import measure_torsion

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[2]


def torsion_errors(mol3, dihedral):
    pos = mol3.GetConformer().GetPositions()
    errs = []
    for (a, b, c, d), target in dihedral.items():
        t = measure_torsion(pos[a], pos[b], pos[c], pos[d])
        e = (t - target + 180.0) % 360.0 - 180.0
        errs.append(abs(e))
    return errs


def one(args):
    path, seed = args
    name = Path(path).stem
    row = {"name": name, "seed": "det" if seed is None else seed}
    mol = Chem.MolFromMolFile(path, removeHs=True)
    if mol is None:
        row["status"] = "ERROR"
        row["err"] = "unreadable"
        return row
    row["heavy"] = mol.GetNumAtoms()
    row["rotb"] = Lipinski.NumRotatableBonds(mol)
    row["rings"] = mol.GetRingInfo().NumRings()
    try:
        if seed is not None:
            random.seed(seed)
        t0 = time.perf_counter()
        s = amsr.FromMol(mol, randomize=seed is not None)
        t1 = time.perf_counter()
        dihedral = {}
        mol2 = amsr.ToMol(s, dihedral=dihedral)
        mol3 = amsr.GetConformer(mol2, dihedral=dihedral)
        t2 = time.perf_counter()
        rmsd = rdMolAlign.GetBestRMS(Chem.Mol(mol3), Chem.Mol(mol))
        errs = torsion_errors(mol3, dihedral)
        row.update(
            status="OK",
            amsr=s,
            rmsd=rmsd,
            n_tors=len(dihedral),
            tors_mean=float(np.mean(errs)) if errs else 0.0,
            tors_max=float(np.max(errs)) if errs else 0.0,
            t_enc=t1 - t0,
            t_build=t2 - t1,
        )
    except Exception as e:
        row["status"] = "ERROR"
        row["err"] = str(e)[:80]
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-j", type=int, default=10)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out", default=str(Path(__file__).parent / "results"))
    a = ap.parse_args()
    files = sorted((ROOT / "data" / "sdf").glob("*.sdf"))
    if a.limit:
        files = files[: a.limit]
    work = [(str(f), s) for f in files for s in [None] + list(range(a.seeds))]
    out = Path(a.out)
    out.mkdir(exist_ok=True)
    with Pool(a.j) as pool:
        rows = pool.map(one, work, chunksize=2)
    keys = [
        "name",
        "seed",
        "status",
        "heavy",
        "rotb",
        "rings",
        "rmsd",
        "n_tors",
        "tors_mean",
        "tors_max",
        "t_enc",
        "t_build",
        "amsr",
        "err",
    ]
    with open(out / "conf.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    ok = [r for r in rows if r["status"] == "OK"]
    r = np.array([x["rmsd"] for x in ok])
    print(
        f"{len(files)} structures, {len(rows)} encodings, {len(ok)} ok, "
        f"median RMSD {np.median(r):.2f}, <1.2 A: {(r < 1.2).mean():.3f}"
    )


if __name__ == "__main__":
    sys.exit(main())
