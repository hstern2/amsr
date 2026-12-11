#!/usr/bin/env python
"""Graph benchmarks for the AMSR manuscript.

1. Round-trip fidelity: SMILES -> AMSR -> molecule, InChI (-FixedH) compared,
   one deterministic and N randomized traversals per molecule.
2. String length: tokens and characters for AMSR (with and without groups),
   SMILES, and DeepSMILES.
3. Speed: encode and decode time per molecule.

Random token strings are in random_bench.py.

Usage: python graph_bench.py [-j JOBS] [--seeds N] [--lenient]
"""

import argparse
import csv
import json
import random
import re
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import deepsmiles
from rdkit import Chem, RDLogger

import amsr
from amsr.encode import FromMolToTokens

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "csv"
SETS = {
    "ChEMBL": DATA / "chembl_35_5000.csv",
    "FDA": DATA / "some_FDA_approved_structures.csv",
    "NP": DATA / "some_ertl_npsubs.csv",
}
SMILES_RE = re.compile(
    r"(\[[^\]]+]|Br?|Cl?|N|O|S|P|F|I|b|c|n|o|s|p|\(|\)|\.|=|#|-|\+|\\|/|:|~|@|\?|>|\*|\$"
    r"|%[0-9]{2}|[0-9])"
)
DS = deepsmiles.Converter(rings=True, branches=True)
STRICT = True
FIELDS = [
    "name",
    "smiles",
    "heavy",
    "status",
    "amsr",
    "len_amsr_tok",
    "len_amsr_chr",
    "len_amsr_nogrp_tok",
    "len_amsr_nogrp_chr",
    "len_smi_tok",
    "len_smi_chr",
    "len_ds_chr",
    "t_enc",
    "t_dec",
    "err",
]


def _init(strict):
    global STRICT
    STRICT = strict


def load(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    return [(r[list(r)[0]], r["SMILES"]) for r in rows]


def inchi(m):
    return Chem.MolToInchi(m, options="-FixedH")


def one(args):
    name, smi, nseeds = args
    out = {"name": name, "smiles": smi}
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        out["skip"] = True
        return out
    out["skip"] = False
    ref = inchi(mol)
    out["heavy"] = mol.GetNumAtoms()
    status = []
    for seed in [None] + list(range(nseeds)):
        try:
            if seed is not None:
                random.seed(seed)
            t0 = time.perf_counter()
            toks = FromMolToTokens(mol, randomize=seed is not None, stringent=STRICT)
            t1 = time.perf_counter()
            s = "".join(toks)
            m2 = amsr.ToMol(s, stringent=STRICT)
            t2 = time.perf_counter()
            status.append("P" if inchi(m2) == ref else "F")
            if seed is None:
                out["amsr"] = s
                out["len_amsr_tok"] = len(toks)
                out["len_amsr_chr"] = len(s)
                out["t_enc"], out["t_dec"] = t1 - t0, t2 - t1
        except Exception as e:
            status.append("E")
            out.setdefault("err", str(e)[:80])
    out["status"] = "".join(status)
    try:
        nogrp = FromMolToTokens(Chem.MolFromSmiles(smi), useGroups=False, stringent=STRICT)
        out["len_amsr_nogrp_tok"] = len(nogrp)
        out["len_amsr_nogrp_chr"] = len("".join(nogrp))
    except Exception:
        pass
    cs = Chem.MolToSmiles(mol)
    out["len_smi_tok"] = len(SMILES_RE.findall(cs))
    out["len_smi_chr"] = len(cs)
    try:
        out["len_ds_chr"] = len(DS.encode(cs))
    except Exception:
        pass
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-j", type=int, default=10)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--lenient", action="store_true", help="stringent=False")
    ap.add_argument("--out", default=str(Path(__file__).parent / "results"))
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(exist_ok=True)
    tag = "_lenient" if a.lenient else ""

    summary: dict[str, dict] = {}
    with Pool(a.j, initializer=_init, initargs=(not a.lenient,)) as pool:
        for label, path in SETS.items():
            recs = load(path)
            if a.limit:
                recs = recs[: a.limit]
            res = pool.map(one, [(n, s, a.seeds) for n, s in recs], chunksize=20)
            res = [r for r in res if not r["skip"]]
            with open(out / f"graph_{label}{tag}.csv", "w", newline="") as fh:
                w = csv.DictWriter(fh, FIELDS, extrasaction="ignore")
                w.writeheader()
                w.writerows(res)
            count = lambda ch: sum(r["status"].count(ch) for r in res)  # noqa: E731
            summary[label] = {
                "molecules": len(res),
                "encodings": sum(len(r["status"]) for r in res),
                "pass": count("P"),
                "fail": count("F"),
                "error": count("E"),
                "all_pass": sum(set(r["status"]) == {"P"} for r in res),
            }
            print(label, summary[label], flush=True)
    with open(out / f"graph_summary{tag}.json", "w") as fh:
        json.dump(summary, fh, indent=1)
        fh.write("\n")


if __name__ == "__main__":
    sys.exit(main())
