#!/usr/bin/env python
"""Fault tolerance: random token strings drawn uniformly from a notation's vocabulary.

For each string, record whether it decodes to a molecule (non-empty, no
exception) and whether RDKit can write that molecule as SMILES.  Vocabularies
come from the benchmark molecules (AMSR tokens; SMILES tokens), so the AMSR
vocabulary includes group tokens.  Both AMSR modes are tested.
"""

import csv
import json
import random
import re
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from rdkit import Chem, RDLogger

import amsr
from amsr.encode import FromMolToTokens

RDLogger.DisableLog("rdApp.*")
RES = Path(__file__).parent / "results"
SMI_RE = re.compile(
    r"(\[[^\]]+]|Br?|Cl?|N|O|S|P|F|I|b|c|n|o|s|p|\(|\)|\.|=|#|-|\+|\\|/|:|~|@|\?|>|\*|\$"
    r"|%[0-9]{2}|[0-9])"
)


def outcome(kind, s):
    try:
        if kind == "smiles":
            m = Chem.MolFromSmiles(s)
            return "writable" if m is not None and m.GetNumAtoms() else "failed"
        m = amsr.ToMol(s, stringent=(kind == "amsr-stringent"))
    except Exception:
        return "failed"
    if m is None or m.GetNumAtoms() == 0:
        return "failed"
    try:
        Chem.MolToSmiles(m)
    except Exception:
        return "decoded"  # a molecule, but RDKit cannot write it
    return "writable"


def run(a):
    kind, vocab, n, seed = a
    return outcome(kind, "".join(random.Random(seed).choices(vocab, k=n)))


def vocabs():
    v = {"amsr": set(), "smiles": set()}
    for lab in ("ChEMBL", "FDA", "NP"):
        for r in csv.DictReader(open(RES / f"graph_{lab}.csv")):
            m = Chem.MolFromSmiles(r["smiles"])
            if m is None:
                continue
            try:
                v["amsr"].update(FromMolToTokens(Chem.Mol(m)))
            except Exception:
                pass
            v["smiles"].update(SMI_RE.findall(Chem.MolToSmiles(m)))
    return {k: sorted(x) for k, x in v.items()}


if __name__ == "__main__":
    N = 5000
    v = vocabs()
    out: dict = {"vocab": {k: len(x) for k, x in v.items()}, "strings_per_cell": N}
    with Pool(10) as p:
        for n in (10, 30, 100):
            out[n] = {}
            for kind, voc in (("amsr-stringent", "amsr"), ("amsr", "amsr"), ("smiles", "smiles")):
                c = Counter(p.map(run, [(kind, v[voc], n, s) for s in range(N)], chunksize=50))
                out[n][kind] = {k: c[k] / N for k in ("writable", "decoded", "failed")}
            print(n, out[n], flush=True)
    with open(RES / "random_summary.json", "w") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")
