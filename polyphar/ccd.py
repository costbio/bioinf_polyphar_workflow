"""The PDB Chemical Component Dictionary: the depositor's chemistry for a co-crystal ligand.

A deposited HETATM block carries coordinates and atom NAMES and no connectivity at all, so
building a dockable record from it means supplying the bonds from somewhere. Perceiving
them from geometry (Open Babel) gets the heavy-atom skeleton right and the bond ORDER,
aromaticity and formal CHARGE wrong often enough to matter: on net1, 7 of 33 co-crystal
records came out with a four-valent NEUTRAL nitrogen, which RDKit refuses ("Explicit
valence for atom # 0 N, 4, is greater than permitted") and Uni-Dock logs as "invalid mol",
so those ligands were silently absent from every draw.

The CCD states, per chemical component, the bond orders and formal charges keyed by the
same atom names the HETATM lines use. Mapping it onto the deposited coordinates BY ATOM
NAME replaces the guess with the reference chemistry, and needs no geometry at all.

One entry per chemical component (`ATP.cif`, `PCF.cif`), cached in the run folder: the set
of components in a panel is small, and a cached entry makes the library build offline and
reproducible.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

URL = "https://files.rcsb.org/ligands/download/{}.cif"
# CCD bond orders are Kekule (aromatic rings alternate SING/DOUB and carry a separate
# pdbx_aromatic_flag), so there is no order-4 case to represent and a V2000 table can be
# written directly from value_order.
ORDER = {"SING": 1, "DOUB": 2, "TRIP": 3, "QUAD": 4}


@dataclass(frozen=True)
class Component:
    """One CCD entry, heavy atoms only (the engine adds ligand hydrogens itself)."""
    resname: str
    atoms: dict          # atom_id -> (element, formal charge)
    bonds: tuple         # ((atom_id, atom_id, order), ...)


def _tokens(line: str) -> list[str]:
    """mmCIF values on one line, honouring quotes -- CCD atom names like O5' and "C1'" are
    quoted, and splitting on whitespace alone corrupts them."""
    out: list[str] = []
    cur, quote = "", None
    for ch in line:
        if quote:
            if ch == quote:
                out.append(cur)
                cur, quote = "", None
            else:
                cur += ch
        elif ch in "'\"" and not cur:
            quote = ch
        elif ch.isspace():
            if cur:
                out.append(cur)
                cur = ""
        else:
            cur += ch
    if cur:
        out.append(cur)
    return out


def _loop(text: str, prefix: str) -> list[dict]:
    """Rows of the `loop_` whose columns start with `prefix`, as {column: value}.

    A deliberately small reader: a CCD component file is one block of short, regular loops,
    and pulling in a full mmCIF parser for two of them is not worth the dependency."""
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if lines[i].strip() != "loop_":
            i += 1
            continue
        j = i + 1
        cols: list[str] = []
        while j < len(lines) and lines[j].strip().startswith("_"):
            cols.append(lines[j].strip())
            j += 1
        if cols and cols[0].startswith(prefix):
            names = [c.split(".", 1)[-1] for c in cols]
            rows = []
            while j < len(lines):
                s = lines[j].strip()
                if not s or s.startswith(("#", "_", "data_")) or s == "loop_":
                    break
                vals = _tokens(s)
                if len(vals) == len(names):
                    rows.append(dict(zip(names, vals)))
                j += 1
            return rows
        i = j
    return []


def parse(text: str, resname: str) -> Component:
    atoms: dict = {}
    for r in _loop(text, "_chem_comp_atom."):
        aid, el = r.get("atom_id"), (r.get("type_symbol") or "").strip().upper()
        if not aid or el in ("H", "D"):
            continue
        try:
            charge = int(float(r.get("charge") or 0))
        except (TypeError, ValueError):
            charge = 0
        atoms[aid] = (el, charge)
    if not atoms:
        raise ValueError(f"{resname}: the CCD entry lists no heavy atoms")
    bonds = []
    for r in _loop(text, "_chem_comp_bond."):
        a1, a2 = r.get("atom_id_1"), r.get("atom_id_2")
        if a1 in atoms and a2 in atoms:     # a bond to a hydrogen is simply not carried
            bonds.append((a1, a2, ORDER.get((r.get("value_order") or "").upper(), 1)))
    return Component(resname.upper(), atoms, tuple(bonds))


def component(resname: str, cache_dir, session=None) -> Component:
    """The CCD entry for `resname`, from the cache or fetched once into it."""
    from polyphar.common import http_session

    resname = str(resname).strip().upper()
    if not resname or not resname.replace("-", "").isalnum():
        raise ValueError(f"{resname!r} is not a chemical component id")
    cache = Path(cache_dir)
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / f"{resname}.cif"
    if path.is_file() and path.stat().st_size:
        return parse(path.read_text(encoding="utf-8"), resname)
    s = session or http_session()
    resp = s.get(URL.format(resname), timeout=60)
    resp.raise_for_status()
    text = resp.text
    if "_chem_comp_atom." not in text:
        raise ValueError(f"{resname}: the CCD response carries no atom loop")
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(path)
    return parse(text, resname)
