from re import escape, match
from typing import Optional

from rdkit import Chem

from .atom import Atom
from .bfs import BFSTree
from .bond import Bond
from .groups import DecodeGroups
from .parity import IsEvenParity
from .pibonds import PiBonds
from .tokens import (
    DIHEDRAL_FOR_BOND_SYMBOL,
    L_BRACKET,
    R_BRACKET,
    SKIP,
    RegExp,
    _insert_implicit_carbon,
)


def _dihedral_ref(candidates, mol, parent=None):
    """Pick dihedral reference: smallest index, but avoid equivalent terminals.

    If the smallest-index candidate is a terminal (degree 1) and there
    are other terminals among the candidates, prefer the smallest-index
    non-terminal instead.  When all candidates are terminals, break ties
    by highest atomic number, then highest bond order to parent (stable
    across group-expansion reorderings where atom index may differ).
    Must match bond.py:_earliestSeenNotIncluding convention.
    """
    pick = min(candidates)
    if mol.GetAtomWithIdx(pick).GetDegree() == 1:
        n_terminals = sum(1 for c in candidates if mol.GetAtomWithIdx(c).GetDegree() == 1)
        if n_terminals > 1:
            non_terminal = [c for c in candidates if mol.GetAtomWithIdx(c).GetDegree() > 1]
            if non_terminal:
                return min(non_terminal)

            # All terminals: pick by highest atomic number, then highest
            # bond order to parent.
            def _sort_key(c):
                bo = 0.0
                if parent is not None:
                    b = mol.GetBondBetweenAtoms(parent, c)
                    if b is not None:
                        bo = b.GetBondTypeAsDouble()
                return (-mol.GetAtomWithIdx(c).GetAtomicNum(), -int(bo * 10), c)

            return min(candidates, key=_sort_key)
    return pick


def _addBond(mol, atom, i, j, bond, dihedral_for_bond):
    atom[i].addBondTo(atom[j])
    n = mol.AddBond(i, j, Chem.BondType.SINGLE) - 1
    s = bond.rdStereo()
    if s is not None:
        mol.GetBondWithIdx(n).SetStereo(s)
    if bond.sym:
        dihedral_for_bond[n] = DIHEDRAL_FOR_BOND_SYMBOL[bond.sym]


def _addAtom(mol, atom, a):
    atom.append(a)
    mol.AddAtom(a.asRDAtom())


def _bondAtom(mol, atom, a, bond, makeBond, stringent, dihedral_for_bond):
    if not makeBond or not a.canBond():
        _addAtom(mol, atom, a)
        return
    for i in reversed(range(len(atom))):
        if atom[i].canBond() and atom[i].canBondWith(a, stringent):
            _addAtom(mol, atom, a)
            _addBond(mol, atom, i, len(atom) - 1, bond, dihedral_for_bond)
            return


def _saturate(atom):
    for i in reversed(range(len(atom))):
        if atom[i].canBond():
            atom[i].isSaturated = True
            return


def _repair_123_triazines(mol):
    """Replace the central N in an aromatic 1,2,3-triazine with carbon."""
    centers = set()
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 6:
            continue
        ring_atoms = [mol.GetAtomWithIdx(i) for i in ring]
        if not all(a.GetIsAromatic() and a.GetAtomicNum() in (6, 7) for a in ring_atoms):
            continue
        nitrogens = [a for a in ring_atoms if a.GetAtomicNum() == 7]
        if len(nitrogens) != 3:
            continue
        ring_indices = set(ring)
        for nitrogen in nitrogens:
            if nitrogen.GetFormalCharge() != 0 or nitrogen.GetDegree() != 2:
                continue
            ring_neighbors = [
                neighbor
                for neighbor in nitrogen.GetNeighbors()
                if neighbor.GetIdx() in ring_indices
            ]
            if len(ring_neighbors) == 2 and all(a.GetAtomicNum() == 7 for a in ring_neighbors):
                centers.add(nitrogen.GetIdx())

    for index in centers:
        atom = mol.GetAtomWithIdx(index)
        atom.SetAtomicNum(6)
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
    return bool(centers)


_SANITIZE = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_CLEANUPCHIRALITY


def _demote_aromatic(mol, indices):
    """Make the given atoms, and the aromatic bonds that touch them, non-aromatic."""
    indices = set(indices)
    for i in indices:
        mol.GetAtomWithIdx(i).SetIsAromatic(False)
    for b in mol.GetBonds():
        if b.GetBeginAtomIdx() in indices or b.GetEndAtomIdx() in indices:
            if b.GetIsAromatic() or b.GetBondType() == Chem.BondType.AROMATIC:
                b.SetIsAromatic(False)
                b.SetBondType(Chem.BondType.SINGLE)


def _has_ring_info(mol):
    """False when partial sanitization left the ring perception undone."""
    try:
        mol.GetRingInfo().NumRings()
    except RuntimeError:
        return False
    return True


def _sanitize(mol):
    """Sanitize mol in place; repair what RDKit rejects instead of raising.

    Aromatic atoms that cannot be Kekulized lose their aromaticity.  A ring
    system too large for RDKit's ring search (BFS limit) is only partially
    sanitized.  A molecule that sanitizes without help is left untouched.
    """
    for _ in range(mol.GetNumAtoms()):
        try:
            Chem.SanitizeMol(mol, _SANITIZE)
            return
        except Chem.KekulizeException as e:
            cause = getattr(e, "cause", None)
            if hasattr(cause, "GetAtomIndices"):
                indices = cause.GetAtomIndices()
            else:
                indices = [a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic()]
            _demote_aromatic(mol, indices)
        except ValueError as e:
            if "BFS" not in str(e):
                raise
            Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_PROPERTIES)
            return
    Chem.SanitizeMol(mol, _SANITIZE)


def _ring(mol, atom, ringStr, bond, stringent, dihedral_for_bond):
    m = match(f"{escape(L_BRACKET)}?([0-9]+){escape(R_BRACKET)}?({escape(SKIP)}*)", ringStr)
    n = int(m.group(1))
    if n < 3:
        return
    nSkip = len(m.group(2))
    for i in reversed(range(len(atom))):
        if not atom[i].canBond():
            continue
        for node in BFSTree(mol.GetAtomWithIdx(i), n - 1):
            j = node.name.GetIdx()
            if not atom[j].canBond() or not atom[i].canBondWith(atom[j], stringent):
                continue
            if nSkip == 0:
                _addBond(mol, atom, i, j, bond, dihedral_for_bond)
                return
            else:
                nSkip -= 1


def ToMol(
    s: str,
    stringent: Optional[bool] = True,
    dihedral: Optional[dict[tuple[int, int, int, int], int]] = None,
) -> Chem.Mol:
    """Convert AMSR to an RDKit Mol

    :param s: AMSR
    :param stringent: try to exclude unstable or synthetically inaccessible molecules
    :param dihedral: return dictionary of dihedral angles, where keys are indices and
        values are angles in degrees
    :return: RDKit Mol
    """
    mol = Chem.RWMol()
    atom: list[Atom] = []
    dihedral_for_bond: dict[int, int] = {}
    makeBond = False
    isSaturated_save = None
    for m in RegExp.finditer(_insert_implicit_carbon(DecodeGroups(s))):
        if m.group("ring"):
            _ring(
                mol,
                atom,
                m.group("ring"),
                Bond(m.group("bond")),
                stringent,
                dihedral_for_bond,
            )
        elif m.group("atom"):
            _bondAtom(
                mol,
                atom,
                Atom(m.group("atom")),
                Bond(m.group("bond")),
                makeBond,
                stringent,
                dihedral_for_bond,
            )
            makeBond = True
        elif m.group("saturate"):
            _saturate(atom)
        elif m.group("molsep"):
            makeBond = False
        elif m.group("ampersand"):
            if isSaturated_save is None:
                for a in reversed(mol.GetAtoms()):
                    j = a.GetIdx()
                    if atom[j].canBond():
                        isSaturated_save = [atom[k].isSaturated for k in range(0, j + 1)]
                        for k in range(0, j):
                            atom[k].isSaturated = True
                        break
            else:
                for k, isSaturated in enumerate(isSaturated_save):
                    atom[k].isSaturated = isSaturated
                for k in range(len(isSaturated_save), len(atom)):
                    atom[k].isSaturated = True
                isSaturated_save = None

    for a in mol.GetAtoms():
        if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            n = len(a.GetBonds())
            if n < 3:
                a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            elif not IsEvenParity([b.GetIdx() for b in a.GetNeighbors()]):
                a.InvertChirality()
    for b in mol.GetBonds():
        k = b.GetIdx()
        if b.GetStereo() in (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOE):
            ai, aj = b.GetBeginAtom(), b.GetEndAtom()
            i, j = ai.GetIdx(), aj.GetIdx()
            ni = [c.GetIdx() for c in ai.GetNeighbors() if c.GetIdx() != j]
            nj = [c.GetIdx() for c in aj.GetNeighbors() if c.GetIdx() != i]
            if len(ni) == 0 or len(nj) == 0:
                b.SetStereo(Chem.BondStereo.STEREONONE)
            else:
                b.SetStereoAtoms(min(ni), min(nj))
    PiBonds(mol, atom, stringent)
    # Extract dihedral angles AFTER PiBonds so bond orders are available
    # for distinguishing equivalent terminals (e.g. =O vs -OH in COOH).
    if dihedral is not None:
        for b in mol.GetBonds():
            k = b.GetIdx()
            if k not in dihedral_for_bond:
                continue
            ai, aj = b.GetBeginAtom(), b.GetEndAtom()
            i, j = ai.GetIdx(), aj.GetIdx()
            ni = [c.GetIdx() for c in ai.GetNeighbors() if c.GetIdx() != j]
            nj = [c.GetIdx() for c in aj.GetNeighbors() if c.GetIdx() != i]
            if ni and nj:
                dihedral[_dihedral_ref(ni, mol, i), i, j, _dihedral_ref(nj, mol, j)] = (
                    dihedral_for_bond[k]
                )
    # Clear spurious E/Z stereo on bonds that are not double bonds.
    # The `_` and `^` tokens encode both E/Z stereo (double bonds) and
    # dihedral angles (rotatable single bonds).  After PiBonds assigns
    # bond orders, clear E/Z on any bond that remained single.
    for b in mol.GetBonds():
        if b.GetBondType() == Chem.BondType.SINGLE and b.GetStereo() != Chem.BondStereo.STEREONONE:
            b.SetStereo(Chem.BondStereo.STEREONONE)
    for i, a in enumerate(atom):
        if a.bangs > 0 and a.canBond():
            mol.GetAtomWithIdx(i).SetNumExplicitHs(a.maxNeighbors - a.nNeighbors)
    mol = mol.GetMol()
    _sanitize(mol)
    if stringent and _has_ring_info(mol) and _repair_123_triazines(mol):
        _sanitize(mol)
    Chem.AssignStereochemistry(mol)
    for a in reversed(mol.GetAtoms()):
        if atom[a.GetIdx()].canBond():
            a.SetBoolProp("_active", True)
            break
    return mol


def ToSmiles(
    s: str, stringent: Optional[bool] = True, isomericSmiles: Optional[bool] = True
) -> str:
    """Convert AMSR to SMILES

    :param s: AMSR
    :param stringent: try to exclude unstable or synthetically inaccessible molecules
    :param isomericSmiles: include stereochemistry
    :return: SMILES
    """
    return Chem.MolToSmiles(ToMol(s, stringent), isomericSmiles=isomericSmiles)
