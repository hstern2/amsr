"""ToMol repairs what RDKit cannot sanitize instead of raising.

Strings below are random token sequences that raised before the repair:
aromatic atoms RDKit could not Kekulize, and a fused ring system too large
for RDKit's ring search.
"""

import pytest
from rdkit import Chem

import amsr

KEKULIZE_FAILURES = [
    "(6bcdN)[20][11][Br-]n(5bNdN)IB-s[42]",
    "S+[11][33]p![tBu][27][OAc](6cdeN)N-[36]",
    "oI-(6cdeN)^^[24][17][NHMe][Cl-][51][OMe]",
]

RING_SEARCH_FAILURE = (
    "(6bcN)[29](5dNbN)[Cl-][10]C+N(5dNeO)[17][OiBu](5dO)K+[39]cI-n[Si][37]."
    "(5bNdN)[Ph]B-[nBu]S6[NMe2](5cNbO)[Tf][29]C:[PO3][23][Tol](5eN)N+:(5cNa"
    "N)IN:(5cNbN)(5bNdO)C`[21](5bNeS)I-[31]S[sBu](6bcdN)[tBu][nHept](5cNbS)"
    "(5bNeN)C+K+N'(6dN)[Cy][31]N+'(5cN)(5dNcO)4o(5cNeS)[Se][33](6deN)(5bNeO"
    ")(6bcdN)[11]S+(5cO)[Ms][nPr]N+`[NHAc][sBu][34](6cdeN)O-[20](5bNeO)(5cN"
    "bN)(5eN)Bn+[CHO][CF3]p!`@(5bO)[25][Cl-](5bNeS)[23]N+'(5dNbS)p!(5eN)(6)"
)


@pytest.mark.parametrize("s", KEKULIZE_FAILURES)
@pytest.mark.parametrize("stringent", [True, False])
def test_unkekulizable_aromatics_are_repaired(s, stringent):
    mol = amsr.ToMol(s, stringent=stringent)
    assert mol.GetNumAtoms() > 0
    Chem.SanitizeMol(mol)  # fully sanitizable afterwards
    assert Chem.MolToSmiles(mol)


@pytest.mark.parametrize("stringent", [True, False])
def test_oversized_ring_system_does_not_raise(stringent):
    mol = amsr.ToMol(RING_SEARCH_FAILURE, stringent=stringent)
    assert mol.GetNumAtoms() > 0


def test_valid_aromatics_are_untouched():
    assert Chem.MolToSmiles(amsr.ToMol("cccccc6")) == "c1ccccc1"
    assert Chem.MolToSmiles(amsr.ToMol("CNcncc5cNcN6C.oC.o")) == "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
