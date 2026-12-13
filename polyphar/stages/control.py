"""Stage 08: the positive control -- redock the panel's own co-crystal ligands.

Implements the DATA-GENERATION half of item 5 of
`docs/superpowers/specs/2026-11-03-statistics-design.md` ("Positive control: does the
score mean anything at all?"): this stage labels the panel's experimental pockets, builds
the co-crystal ligand library and docks it against the whole panel. Judging those draws --
self-recovery rank, redocking RMSD, library percentile at home, and the verdict that comes
out of them -- is statistical ANALYSIS and lives in the analysis repo, which reads this
stage's output tree.

Why it exists
    The receptors are ~63% AlphaFold models and the engine carries an uncharacterised
    +0.33 kcal/mol offset from smina. Nothing else in the pipeline anchors a score to real
    binding, and the usual anchor -- the approved HCC drugs' own targets -- is unavailable,
    because the subtype gene lists do not contain them. What IS available is the panel's
    own crystallography: a pocket with a drug-like ligand sitting in it is a site a
    molecule is KNOWN to bind, in this very dataset, at these very coordinates.

What is docked, and why that
    Every labelled ligand is docked against the WHOLE panel, so the draws carry both axes
    an analysis may want: within-ligand across targets (does a ligand score best at the
    pocket it was crystallised in?) and within-target across ligands (does it outrank the
    production library there?). `07_docking/df_results_<home>.csv` and
    `08_control/docking/df_results_<home>.csv` are from the same receptor PDBQT, the same
    box and the same engine, so only the ligand set differs between them. Replicate 0's
    poses are kept (`--poses first`) because a redocking RMSD against the deposited
    coordinates is measured on them.

    None of those numbers are computed here: the per-target docking summaries, the poses
    and labels.csv are this stage's output, and the analysis repo is what judges them.

The label, and what it is NOT
    `docs/superpowers/specs/2026-11-03-panel-selection-spikes/rg_calibrate.py` labelled 687
    experimental pockets this way for the Rg calibration; its criterion is reused verbatim
    here (SKIP, CONTACT, MIN_FRAC, MIN_HEAVY, MAX_HEAVY) rather than reinvented. Two
    deliberate differences: the pockets labelled are the PANEL's targets
    (06_targets/final_targets.csv), because only a pocket in the panel can have a
    self-rank at all; and the extracted chain is found through the target's own
    `Receptor_Path` (03_pdbfixer/<acc>/<file> -> 02_structures/<acc>/<file>) instead of by
    splitting the pocket file name on "_res_P", which is a DoGSiteScorer-2-only spelling
    and silently misses chimeric chains, whose pocket files carry an extra `<acc>_` prefix.

    Coordinates line up because pdbfixer leaves existing heavy atoms where they are:
    `pockets.py` `_author_atoms`/`_lookup` map pocket residues back to the extracted chain
    within 0.001 A, and the claim was re-checked for this stage (2026-11-04) on
    tests/fixtures -- all 788 heavy atoms of 2mjw_A and all 719 of 2mjw_B's first model
    come back through `fix_one` byte-identical in the PDB's 3-decimal representation, so
    the 0.001 A tolerance is not merely satisfied, it is never exercised.

    CAVEAT (it travels with the output, in the JSON and in summary.md, because the number
    will be quoted by people who never read this file): see `CAVEAT`.

How it reuses `dock`
    There is ONE docking path in this repo and this stage does not add a second. It builds
    a ligand SDF, then calls `dock.units` / `dock.run` with
      * `library=` -- the co-crystal SDF, docked as given (`dock._library_path`, and with
        it the `ligands` stage's prepared e-Drug3D, is bypassed), and
      * a `ControlLayout` -- the same run folder with `docking` redirected to
        08_control/docking, so the production results in 07_docking are untouched.
    Receptor preparation, boxes, unit keys, resume, discards, provenance, failed.tsv and
    the per-target summaries are therefore literally dock's, and a (target, replicate)
    here is the same kind of object as a (target, replicate) there.

    `--poses` is forced to `first` (replicate 0's poses are what a redocking RMSD is
    measured on) and the replicate count is this stage's own `--control-replicates`
    (default 1): the control asks a different question from the production run and does
    not need its jitter budget.

Outputs in 08_control/
    labels.csv              one row per panel target: its co-crystal ligand, or why not
    docking/                dock's own output tree for the co-crystal library:
                            df_results_<target>.csv, poses.sdf, the replicates and
                            dock's own manifest
    failed.tsv, manifest.json (written last = done)

Determinism: labelling and the ligand SDF are built in the parent process over sorted
inputs, and dock's own parallel part writes one file per unit, so `--nprocs` cannot change
a byte of the output. Resume: `units()` returns 0 once the manifest's fingerprint matches.
"""

from __future__ import annotations

import csv
import json
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

from polyphar import ccd
from polyphar.common import RunLayout, WorkUnits, append_failure, sha256_file, write_manifest
from polyphar.stages import dock

STAGE = "control"
DIRNAME = "08_control"
DOCKING_DIRNAME = "docking"
# Inside <run>/inputs so `dock._raw_library_path` never tries to copy it anywhere (and so
# the ligand set that produced the control sits with the run's other inputs).
LIBRARY = "inputs/control_cocrystal_ligands.sdf"
# One CCD entry per chemical component, kept with the run: a panel uses few components, and
# a cached entry makes the library build reproducible and offline after the first run.
CCD_CACHE = "inputs/ccd"
DEFAULT_REPLICATES = 1
# The molblock's program line, written in place of Open Babel's MMDDYYHHmm stamp: the SDF
# must be a function of the coordinates alone, or the library hash (and with it every unit
# key) changes at the next minute boundary.
PROGRAM_LINE = " polyphar-control      3D"

# --- the co-crystal label (rg_calibrate.py's criterion, unchanged) ----------------------
CONTACT = 4.5       # A, ligand heavy atom to pocket lining atom
MIN_FRAC = 0.70     # share of the ligand's heavy atoms that must be in contact
MIN_HEAVY = 12      # drug-like size range, heavy atoms
MAX_HEAVY = 60

# water, ions, buffers, cryoprotectants, glycans, lipids and detergents: present in
# crystals but not evidence of a drug-binding site. Verbatim from rg_calibrate.py.
SKIP = set("""HOH DOD UNX UNK
NAG MAN BMA FUC GAL GLC NDG SIA XYS RAM BGC A2G
GOL EDO PEG PGE PG4 1PE 2PE P6G MPD DMS DMF TRS ACT ACY FMT OXL
SO4 PO4 NO3 CO3 EPE MES CIT TAR FLC IMD BME DTT TCE MLI
CL NA K MG CA ZN FE FE2 MN CU CU1 NI CD HG IOD BR CS SR BA CO PT AU AG
CLR POV PLM OLA MYR STE LDA C8E BOG DDQ LMT PC1 PEE PCW HEM HEC""".split())

CAVEAT = (
    "SANITY CHECK, NOT AN OPTIMISATION TARGET. "
    "(1) THE EASIEST BENCHMARK IN THE FIELD, and this is the largest bias here: the home "
    "pocket is the HOLO conformation, induced-fit around this very ligand. DoGSiteScorer "
    "ran on the pdbfixer structure, i.e. the holo backbone with the heterogens stripped, "
    "so self-docking recovers a pose into a receptor whose side chains are already "
    "arranged for it. A passing self-recovery rank and a passing redocking RMSD say the "
    "engine and the pocket are not broken; they say nothing about cross-docking, about "
    "the ~63% of the panel that is AlphaFold, or about absolute affinity. "
    "(2) The co-crystal label says a drug-like ligand was observed in that pocket; its "
    "absence says nothing about druggability, because most such structures were solved "
    "apo. The label is biased toward LARGE pockets (a 12-60 heavy-atom ligand needs room) "
    "and toward WELL-STUDIED proteins (crystallographers solve complexes for sites they "
    "already care about). "
    "(3) \"DRUG-LIKE LIGAND\" OVERSTATES THE CRITERION, which is only a 12-60 heavy-atom "
    "non-solvent HETATM residue in contact with the lining. Across 1,142 net2 chains the "
    "commonest labelled codes are PSU 49 (pseudouridine), 7PE 22 (a PEG oligomer the SKIP "
    "list misses), NAP 20, OMG 19, FAD 18, ATP 12, ADP 10: about 14% modified RNA residues "
    "and about 10% nucleotide cofactors, neither of which is a drug. "
    "(4) WHAT A PASS LICENSES, exactly: within THIS panel and THIS engine, a molecule "
    "scores better at the site it is known to occupy than at ~95% of other panel sites, "
    "recovers that site's deposited pose, and outranks the production library there -- so "
    "a within-target percentile carries site-discriminative content. Nothing about "
    "absolute affinity, and nothing that calibrates the threshold x min_targets surface. "
    "In particular the self-rank is a relative within-ligand comparison and is therefore "
    "INVARIANT to any monotone transform applied uniformly across targets, including the "
    "+0.33 kcal/mol smina offset, which cancels exactly: the control cannot detect the "
    "defect its own rationale names. "
    "Nothing in the pipeline may be tuned to raise these numbers: they exist to say "
    "whether a score and a pocket mean anything at all, and a tuned control answers "
    "nothing.")

LABEL_COLUMNS = ["Target", "UniProt_ID", "Pocket", "Ligand_ID", "Ligand", "Chain",
                 "Residue", "Heavy_Atoms", "Contact_Fraction", "Redocked", "Reason"]


# --- small geometry helpers --------------------------------------------------------------

def _dist2(a, b) -> float:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2


def centroid(xyz) -> tuple:
    n = len(xyz)
    return tuple(sum(p[k] for p in xyz) / n for k in range(3))


def contact_fraction(ligand_xyz, pocket_xyz, cutoff: float = CONTACT) -> float:
    """Share of the ligand's heavy atoms within `cutoff` of any pocket atom."""
    if not ligand_xyz:
        return 0.0
    c2 = cutoff * cutoff
    hit = sum(1 for a in ligand_xyz if any(_dist2(a, b) <= c2 for b in pocket_xyz))
    return hit / len(ligand_xyz)


# --- PDB reading --------------------------------------------------------------------------

def _xyz(line) -> tuple | None:
    try:
        return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    except ValueError:
        return None


def _is_heavy(line) -> bool:
    el = (line[76:78].strip() or line[12:14].strip()).upper()
    return not el.startswith(("H", "D"))


def het_groups(path) -> dict:
    """{(resname, chain, residue): [heavy-atom coordinates]} of the drug-like-candidate
    HETATM residues of a PDB file's FIRST model. SKIP residues are left out here, size is
    checked by the caller (the counts belong in labels.csv)."""
    out: dict = {}
    try:
        fh = open(path, encoding="utf-8", errors="replace")
    except OSError:
        return {}
    with fh:
        for line in fh:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("HETATM") or not _is_heavy(line):
                continue
            resn = line[17:20].strip()
            if resn in SKIP:
                continue
            c = _xyz(line)
            if c is not None:
                out.setdefault((resn, line[21], line[22:27].strip()), []).append(c)
    return out


def _element(line) -> str:
    el = (line[76:78].strip() or line[12:14].strip()).upper()
    return "".join(ch for ch in el if ch.isalpha()) or "X"


def het_atoms(path, key) -> list:
    """[(x, y, z, element)] for the heavy atoms of one HETATM residue of a PDB file's first
    model: the DEPOSITED coordinates readout 2 measures the redocked pose against."""
    out = []
    for line in het_lines(path, key):
        if not _is_heavy(line):
            continue
        c = _xyz(line)
        if c is not None:
            out.append((c[0], c[1], c[2], _element(line)))
    return out


def het_lines(path, key) -> list:
    """The verbatim HETATM lines of one residue of a PDB file's first model, hydrogens
    included (Open Babel reads what the crystallographer deposited)."""
    out = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("ENDMDL"):
                break
            if (line.startswith("HETATM")
                    and (line[17:20].strip(), line[21], line[22:27].strip()) == key):
                out.append(line.rstrip("\n"))
    return out


def pocket_atoms(path, hetatm: bool = False) -> list:
    """Heavy-atom coordinates of a DoGSiteScorer pocket residue file.

    ATOM only by default -- the protein lining, which is what rg_calibrate.py contacted the
    ligand against, so the label here is the same label. `hetatm=True` adds HETATM, which
    is the atom set `dock.pocket_box` builds the docking box from, so the geometry of
    readout 2 is measured against the same atoms that defined the box."""
    out = []
    tags = ("ATOM", "HETATM") if hetatm else ("ATOM",)
    try:
        fh = open(path, encoding="utf-8", errors="replace")
    except OSError:
        return []
    with fh:
        for line in fh:
            if line.startswith(tags) and _is_heavy(line):
                c = _xyz(line)
                if c is not None:
                    out.append(c)
    return out


# --- labelling ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Label:
    target: str            # dock's target label, f"{Protein}_{Pocket}"
    accession: str
    pocket_rel: str
    ligand_id: str         # the SDF <ID>; unique per (pocket, ligand residue)
    resname: str
    chain: str
    residue: str
    heavy_atoms: int
    contact: float
    chain_pdb: Path
    key: tuple


def chain_pdb_of(layout, target) -> Path | None:
    """The EXTRACTED CHAIN behind a target's receptor, which still has its HETATM records
    (pdbfixer strips heterogens, so 03_pdbfixer is no use here), or None for an AlphaFold
    model -- a prediction has no co-crystal ligand to find.

    Derived from Receptor_Path, not from the pocket file name: `pocket_filename` spells
    DoGSite3 output differently from DoGSiteScorer 2, and a chimeric chain's pocket file
    carries an extra `<accession>_` prefix that the name-splitting approach mistakes for
    part of the chain's file name."""
    if target.alphafold:
        return None
    parts = Path(target.receptor_rel).parts
    if len(parts) < 2 or parts[0] != layout.pdbfixer.name:
        return None
    return layout.structures.joinpath(*parts[1:])


def _ligand_id(accession: str, target: str, resname: str, chain: str, residue: str) -> str:
    stem = f"{accession}_{target}_{resname}_{chain or 'x'}{residue}"
    return "".join(ch if (ch.isalnum() or ch in "-_") else "-" for ch in stem)


def label_target(layout, target) -> tuple:
    """(Label or None, reason it has none). The reason is "" for a labelled target."""
    chain = chain_pdb_of(layout, target)
    if chain is None:
        return None, "AlphaFold model: no co-crystal ligand exists"
    if not chain.is_file():
        return None, f"extracted chain {dock._rel(chain, layout.run_dir)} not found"
    pocket = layout.run_dir / target.pocket_rel
    lining = pocket_atoms(pocket)
    if not lining:
        return None, f"pocket {target.pocket_rel} has no heavy ATOM records"
    groups = het_groups(chain)
    if not groups:
        return None, "no non-solvent HETATM residue in the extracted chain"
    sized = {k: v for k, v in groups.items() if MIN_HEAVY <= len(v) <= MAX_HEAVY}
    if not sized:
        return None, (f"no HETATM residue of {MIN_HEAVY}-{MAX_HEAVY} heavy atoms "
                      f"(largest: {max(len(v) for v in groups.values())})")
    best, best_frac = None, 0.0
    for key in sorted(sized):               # sorted: the pick cannot depend on file order
        frac = contact_fraction(sized[key], lining)
        if frac > best_frac:
            best, best_frac = key, frac
    if best is None or best_frac < MIN_FRAC:
        return None, (f"no ligand with >= {MIN_FRAC:.0%} of its heavy atoms within "
                      f"{CONTACT:g} A of the pocket (best {best_frac:.0%})")
    resname, ch, residue = best
    acc = _accession_of(target.pocket_rel)
    return Label(target.label, acc, target.pocket_rel,
                 _ligand_id(acc, target.label, resname, ch, residue),
                 resname, ch, residue, len(sized[best]), best_frac, chain, best), ""


def _accession_of(pocket_rel: str) -> str:
    """The accession folder of `04_pockets/<accession>/<pocket file>`."""
    parts = Path(pocket_rel).parts
    return parts[1] if len(parts) > 1 else ""


def _physical(label) -> tuple:
    """What makes two Labels the SAME physical ligand: one residue of one extracted chain."""
    return (str(label.chain_pdb), label.key)


def label_targets(layout, targets) -> tuple:
    """([Label], [(target label, reason)]) over every panel target, in target order.

    DE-DUPLICATED PER PHYSICAL LIGAND. DoGSiteScorer reports nested subpockets, and a
    ligand filling a parent pocket usually also fills its subpocket (verified: ADP reaches
    contact 1.00 against both `_res_P_1` and `_res_P_1_1`). Keyed on
    (accession, target, resname, chain, residue), `_ligand_id` would give that one molecule
    two ligand IDs, two SDF records, two self-ranks and two redocking RMSDs -- n inflated
    with no information added, and the nested pair correlated almost perfectly. One row per
    physical ligand, the pocket it is most completely enclosed by (highest contact
    fraction, ties to the lexicographically first target) winning; the others are reported
    as unlabelled with the pocket that took them."""
    best: dict = {}
    reasons = []
    for t in sorted(targets, key=lambda t: t.label):
        label, why = label_target(layout, t)
        if label is None:
            reasons.append((t.label, why))
            continue
        key = _physical(label)
        kept = best.get(key)
        if kept is None or label.contact > kept.contact:
            if kept is not None:
                reasons.append((kept.target, _DUPLICATE.format(
                    res=kept.resname, other=label.target, frac=label.contact)))
            best[key] = label
        else:
            reasons.append((t.label, _DUPLICATE.format(
                res=label.resname, other=kept.target, frac=kept.contact)))
    labels = sorted(best.values(), key=lambda x: x.target)
    return labels, sorted(reasons)


_DUPLICATE = ("the same physical ligand {res} is already labelled on {other} (contact "
              "{frac:.0%}), a nested pocket of the same chain: counted once, there")


# --- the ligand SDF -----------------------------------------------------------------------

def ligand_record(pdb_lines, ligand_id: str, name: str) -> str:
    """One SDF record for a co-crystal ligand, from its deposited HETATM lines.

    Open Babel perceives the bonds from the coordinates: a crystallographic HETATM block
    carries no connectivity. Connectivity from geometry is reliable for a 12-60 heavy-atom
    organic ligand; bond ORDER and protonation are the parts that can come out wrong, and
    that is recorded in the JSON `source`. Hydrogens are not added here -- the engine adds
    ligand hydrogens itself (dock.LIGAND_ADDH), exactly as for the production library."""
    from openbabel import pybel

    pybel.ob.obErrorLog.SetOutputLevel(0)
    text = "\n".join([*pdb_lines, "END", ""])
    mol = pybel.readstring("pdb", text)
    if not mol.atoms:
        raise ValueError(f"{ligand_id}: Open Babel read no atoms")
    mol.title = ligand_id
    mol.data["ID"] = ligand_id
    mol.data["name"] = name
    out = mol.write("sdf")
    # Open Babel stamps the molblock's program line with MMDDYYHHmm. Left in, the library's
    # sha256 changes on every minute boundary, which changes dock's unit keys and re-docks
    # the whole control. The line is replaced with a fixed one.
    lines = out.split("\n")
    if len(lines) > 1:
        lines[1] = PROGRAM_LINE
    out = "\n".join(lines)
    if dock.END not in out:
        out = out.rstrip("\n") + f"\n{dock.END}\n"
    return out


def _atom_name(line) -> str:
    return line[12:16].strip()


def _altloc_ok(line) -> bool:
    """Keep one conformer of a disordered ligand: the blank altloc, else 'A'."""
    a = line[16:17]
    return a in (" ", "", "A")


def ligand_record_ccd(pdb_lines, ligand_id: str, name: str, comp) -> str:
    """One SDF record built from the DEPOSITED coordinates and the CCD's chemistry.

    The coordinates are the crystallographer's; the bond orders and formal charges are the
    chemical component's, matched by ATOM NAME, which is the same identifier in both. So
    nothing about the molecule is inferred from geometry -- which is where
    `ligand_record`'s Open Babel path goes wrong (see polyphar.ccd).

    Raises when the deposited block and the component do not correspond: unknown atom
    names, an element that disagrees, or a skeleton that falls into pieces because atoms
    are missing from the model. The caller falls back and records why -- a WRONG record
    that parses is worse than a missing one, because it docks and scores."""
    heavy = [l for l in pdb_lines if _is_heavy(l) and _altloc_ok(l)]
    atoms, seen = [], set()
    unknown, mismatched = [], []
    for line in heavy:
        aid = _atom_name(line)
        if aid in seen:                 # a repeated name is a second conformer: keep one
            continue
        xyz = _xyz(line)
        if xyz is None:
            continue
        spec = comp.atoms.get(aid)
        if spec is None:
            unknown.append(aid)
            continue
        el, charge = spec
        if _element(line) != el:
            mismatched.append(f"{aid} ({_element(line)} vs CCD {el})")
            continue
        seen.add(aid)
        atoms.append((aid, xyz, el, charge))
    if unknown:
        raise ValueError(f"{ligand_id}: {len(unknown)} atom name(s) are not in CCD "
                         f"{comp.resname}: {','.join(sorted(unknown)[:6])}")
    if mismatched:
        raise ValueError(f"{ligand_id}: element disagrees with CCD {comp.resname} for "
                         f"{'; '.join(mismatched[:6])}")
    if not atoms:
        raise ValueError(f"{ligand_id}: no heavy atom of CCD {comp.resname} is modelled")
    index = {aid: i + 1 for i, (aid, _x, _e, _c) in enumerate(atoms)}
    bonds = [(index[a], index[b], o) for a, b, o in comp.bonds
             if a in index and b in index]
    # A ligand modelled with atoms missing can lose the bonds that held it together, and a
    # fragmented record docks as unconnected pieces. That is not a record to hand an engine.
    adj: dict = {i: set() for i in index.values()}
    for a, b, _o in bonds:
        adj[a].add(b)
        adj[b].add(a)
    stack, reached = [1], {1}
    while stack:
        for nxt in adj[stack.pop()]:
            if nxt not in reached:
                reached.add(nxt)
                stack.append(nxt)
    if len(reached) != len(atoms):
        raise ValueError(f"{ligand_id}: the modelled atoms of CCD {comp.resname} are not "
                         f"one connected molecule -- {len(atoms) - len(reached)} of "
                         f"{len(atoms)} are unreachable from the first")
    out = [ligand_id, PROGRAM_LINE, "",
           f"{len(atoms):3d}{len(bonds):3d}  0  0  0  0  0  0  0  0999 V2000"]
    for _aid, (x, y, z), el, _charge in atoms:
        out.append(f"{x:10.4f}{y:10.4f}{z:10.4f} {el.capitalize():<3s} 0  0  0  0  0  0  0"
                   f"  0  0  0  0  0")
    for a, b, o in bonds:
        out.append(f"{a:3d}{b:3d}{o:3d}  0  0  0  0")
    charged = [(i + 1, c) for i, (_a, _x, _e, c) in enumerate(atoms) if c]
    for k in range(0, len(charged), 8):     # at most 8 per M  CHG line
        chunk = charged[k:k + 8]
        out.append("M  CHG" + f"{len(chunk):3d}"
                   + "".join(f"{i:4d}{c:4d}" for i, c in chunk))
    out += ["M  END", "> <ID>", ligand_id, "", "> <name>", str(name), "", dock.END, ""]
    return "\n".join(out)


def write_control_library(labels, path: Path, ccd_cache=None, session=None,
                          provenance: dict | None = None) -> list:
    """Write the co-crystal SDF (atomically, only when its bytes change, so a rerun does
    not invalidate dock's library hash). Returns [(ligand id, reason)] for the ligands that
    could not be converted at all.

    With `ccd_cache`, each record is built from the deposited coordinates plus the PDB
    Chemical Component Dictionary's bond orders and formal charges (polyphar.ccd), and
    falls back to Open Babel's perception only for a component the CCD cannot supply or
    that does not correspond to what was modelled. `provenance`, when given, is filled with
    {ligand id: "ccd" | "openbabel (...)"} so the manifest can say which ligands rest on a
    guess. Without `ccd_cache` the behaviour is the old perception-only one."""
    records, failed = [], []
    how = provenance if provenance is not None else {}
    for label in labels:
        lines = het_lines(label.chain_pdb, label.key)
        record = None
        if ccd_cache is not None:
            # The CCD first: it is the depositor's chemistry rather than a perception of it.
            try:
                comp = ccd.component(label.resname, ccd_cache, session)
                record = ligand_record_ccd(lines, label.ligand_id, label.resname, comp)
                how[label.ligand_id] = "ccd"
            except Exception as exc:                 # noqa: BLE001 - reported, not raised
                how[label.ligand_id] = (f"openbabel (CCD unusable: "
                                        f"{type(exc).__name__}: {exc})")
        if record is None:
            try:
                record = ligand_record(lines, label.ligand_id, label.resname)
                how.setdefault(label.ligand_id, "openbabel")
            except Exception as exc:                 # noqa: BLE001 - reported, not raised
                failed.append((label.ligand_id, f"SDF conversion failed: "
                                                f"{type(exc).__name__}: {exc}"))
                continue
        records.append(record)
    text = "".join(records)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not (path.is_file() and path.read_text(encoding="utf-8") == text):
        _atomic_text(path, text)
    return failed


def _atomic_text(path: Path, text: str) -> None:
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as fh:
            fh.write(text)
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


# --- the dock delegation ------------------------------------------------------------------

class ControlLayout(RunLayout):
    """The run folder with `docking` pointed at 08_control/docking.

    Everything `dock` writes -- receptor PDBQTs, unit markers, replicates, df_results_*,
    poses, discarded.tsv, its own manifest -- lands there, so the production results in
    07_docking are neither read nor touched by the control."""

    @property
    def docking(self) -> Path:
        return self.run_dir / DIRNAME / DOCKING_DIRNAME


def stage_dir(layout) -> Path:
    return layout.run_dir / DIRNAME


def library_path(layout) -> Path:
    return layout.run_dir / LIBRARY


def dock_args(args):
    """dock's namespace for the control run: this stage's replicate count, `--poses first`
    (replicate 0's poses are readout 2), and the engine options as given."""
    return SimpleNamespace(
        nprocs=int(getattr(args, "nprocs", 1)),
        dry_run=False,
        no_notify=bool(getattr(args, "no_notify", False)),
        library=getattr(args, "library", dock.DEFAULT_LIBRARY),
        seed=int(getattr(args, "seed", dock.DEFAULT_SEED)),
        replicates=int(getattr(args, "control_replicates", None) or DEFAULT_REPLICATES),
        threads_per_job=int(getattr(args, "threads_per_job", dock.DEFAULT_TPJ)),
        unit_timeout=int(getattr(args, "unit_timeout", None) or dock.DEFAULT_UNIT_TIMEOUT),
        engine=dock.engine_name(args),
        search_mode=getattr(args, "search_mode", None),
        batch_size=getattr(args, "batch_size", None),
        box_padding=dock.box_padding(args),
        # None = the engine's own default, which is what the recorded control draws used.
        # Raising it does not change the search, only how much of its funnel is written --
        # the one way to tell a pose the search never found from one it ranked below the
        # cut, which rank-1 RMSD alone cannot distinguish.
        num_modes=dock.num_modes(args),
        poses=dock.POSES_FIRST,
    )


def slots(args, threads_per_job: int = 1):
    """The control runs dock's units, so it parallelises exactly as dock does."""
    return dock.slots(dock_args(args), threads_per_job)


def calibration_tool(args) -> str:
    """dock's calibration entry: the unit is one ligand through the same engine."""
    return dock.calibration_tool(dock_args(args))


# --- pose reading -------------------------------------------------------------------------

def best_poses(poses_sdf, score_field: str | None = None) -> dict:
    """{ligand id: (score, [(x, y, z, element)], reason)} for the BEST pose of each ligand
    in one engine output, chosen on the score rather than on record order. `reason` is ""
    for a readable molblock and says why not otherwise -- an unreadable pose is still the
    best pose and still counts."""
    best: dict = {}
    for rec in dock._records(dock._read_text(poses_sdf)):
        lid = rec.fields.get("ID")
        if not lid:
            title = rec.lines[0].strip()
            lid = title[len(dock.TITLE_PREFIX):] if title.startswith(dock.TITLE_PREFIX) \
                else title
        score = dock._pose_score(rec, poses_sdf, f"a pose of {lid}", score_field)
        if lid in best and best[lid][0] <= score:
            continue
        xyz, why = _molblock_heavy_atoms(rec.lines)
        best[lid] = (score, xyz, why)
    return best


def _molblock_heavy_atoms(lines) -> tuple:
    """([(x, y, z, element)], reason) for an SDF record's molblock.

    Only the V2000 connection table is parsed, which is what both engines write. A record
    this cannot read returns an empty list AND a reason, and the caller counts it AGAINST
    both readouts rather than dropping it from the denominator -- an unreadable pose is a
    pose that did not land in the pocket as far as anything downstream can tell."""
    if len(lines) < 4:
        return [], "molblock shorter than a counts line"
    counts = lines[3]
    if "V3000" in counts.upper():
        return [], ("V3000 connection table: the counts line carries no atom count and "
                    "the atom block is not parsed here")
    try:
        natoms = int(counts[0:3])
    except (ValueError, IndexError):
        return [], f"unparseable counts line {counts.strip()!r}"
    if natoms <= 0:
        return [], f"counts line declares {natoms} atoms"
    out, bad = [], 0
    for line in lines[4:4 + natoms]:
        try:
            x, y, z = float(line[0:10]), float(line[10:20]), float(line[20:30])
        except ValueError:
            bad += 1
            continue
        el = line[31:34].strip().upper()
        if el in ("H", "D"):
            continue
        out.append((x, y, z, el))
    if not out:
        return [], (f"no heavy atom among the {natoms} declared"
                    + (f" ({bad} unparseable)" if bad else ""))
    return out, ""


# --- outputs --------------------------------------------------------------------------------

def _write_csv(path: Path, columns, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=columns)
            w.writeheader()
            for row in rows:
                w.writerow({c: row.get(c, "") for c in columns})
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


# --- fingerprint / resume -------------------------------------------------------------------

def _dock_fingerprint(layout) -> str | None:
    try:
        data = json.loads((ControlLayout(layout.run_dir).docking
                           / "manifest.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data.get("fingerprint")


def fingerprint(layout, args) -> str | None:
    """What the finished outputs depend on: the panel, the co-crystal library, the docking
    that was actually done (dock's own fingerprint), and the constants that define the
    label. None when the control docking has not finished, so nothing can match."""
    import hashlib

    lib = library_path(layout)
    dock_fp = _dock_fingerprint(layout)
    if dock_fp is None or not lib.is_file() or not layout.final_targets_csv.is_file():
        return None
    payload = json.dumps({
        "targets": sha256_file(layout.final_targets_csv),
        "library": sha256_file(lib),
        "dock": dock_fp,
        "label": [CONTACT, MIN_FRAC, MIN_HEAVY, MAX_HEAVY, sorted(SKIP)],
        # where the ligands' CHEMISTRY came from. The library sha256 above already moves
        # when the records change, but the source is recorded in its own right so a run
        # that fell back to perception for every ligand is never mistaken for a CCD run.
        "chemistry": "perceived" if bool(getattr(args, "no_ccd", False)) else "ccd",
    }, sort_keys=True)
    return hashlib.sha256(payload.encode()).hexdigest()


def _prepared_only(layout) -> bool:
    """Whether the manifest on disk is a run that stopped BEFORE the engine.

    That pass writes the co-crystal library and nothing else, and its own message tells the
    operator to work the bundle on a GPU host and run `polyphar control` again, so the
    finished docking is recorded by this stage. Three separate resume gates each had to be
    taught that this is not a finished stage, so the test is written once here."""
    try:
        data = json.loads((stage_dir(layout) / "manifest.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return bool((data.get("counts") or {}).get("prepared_only"))


def needs_rerun(layout, args) -> str | None:
    """Why a control with nothing left to dock must still run again, or None.

    `run` skips any stage with 0 units and a manifest, and after the bundle is merged the
    control has exactly that shape -- every draw recorded, but a manifest from the
    prepared-only pass, which is not a finished stage. So the finishing pass was
    unreachable from `polyphar run` for the same reason it was unreachable from
    `_finished`, and fixing only the latter moved the skip one layer out instead of
    removing it. This is the hook `run` provides for it."""
    if _prepared_only(layout):
        return ("its last pass only prepared the co-crystal library and stopped before the "
                "engine, so the finished docking was never recorded")
    return None


def _finished(layout, args) -> bool:
    try:
        data = json.loads((stage_dir(layout) / "manifest.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    # Preparing is not finishing: without this the re-run the prepared-only pass asks for
    # short-circuited here and returned its counts, so on a GPU-less host the stage never
    # recorded its own finished manifest even with every draw complete on disk.
    # Re-running is safe for those draws, because write_control_library rewrites the SDF
    # only when its bytes change, so the library hash the unit keys embed does not move.
    if _prepared_only(layout):
        return False
    fp = fingerprint(layout, args)
    return bool(fp) and data.get("fingerprint") == fp



def add_arguments(parser) -> None:
    dock.add_engine_options(parser)
    parser.add_argument("--control-replicates", type=dock._positive_int,
                        default=DEFAULT_REPLICATES,
                        help=f"independent draws per target for the CONTROL docking "
                             f"(default {DEFAULT_REPLICATES}); the control asks whether a "
                             f"score means anything, not how much it jitters")
    parser.add_argument("--no-ccd", action="store_true",
                        help="build the co-crystal records with Open Babel's bond "
                             "perception alone, as before the CCD was used. The default "
                             "takes bond orders and formal charges from the PDB Chemical "
                             "Component Dictionary and uses perception only as a fallback; "
                             "perception produced chemically impossible records (a neutral "
                             "four-valent N) that the engine refused outright")


def units(layout, args):
    """Ligands still to draw for the control docking (0 once the stage has finished on
    exactly these inputs). The basis is dock's -- one ligand through the engine -- so the
    ETA uses dock's measured rate (eta.CALIBRATION_ALIAS)."""
    if _finished(layout, args):
        return WorkUnits(0, "ligands")
    lib = library_path(layout)
    if lib.is_file():
        return dock.units(ControlLayout(layout.run_dir), dock_args(args), library=lib)
    # No library yet (the first run, or one whose library was removed): label in memory to
    # get the exact ligand count. It reads two files per target and writes nothing, so
    # `--dry-run` and `polyphar estimate` stay read-only. An EXISTING library is trusted as
    # it stands: `run` rewrites it before docking, so a count taken against a stale one is
    # only ever the ETA of a pass that is about to relabel anyway.
    try:
        targets = dock.read_targets(layout)
    except (FileNotFoundError, ValueError):
        return WorkUnits(0, "ligands")
    labels, _ = label_targets(layout, targets)
    reps = int(getattr(args, "control_replicates", None) or DEFAULT_REPLICATES)
    return WorkUnits(len(labels) * len(targets) * reps, "ligands")


def run(layout, args, progress) -> dict:
    d = stage_dir(layout)
    if _finished(layout, args):
        data = json.loads((d / "manifest.json").read_text(encoding="utf-8"))
        return data.get("counts") or {}
    d.mkdir(parents=True, exist_ok=True)
    (d / "failed.tsv").write_text("item\tstage\treason\n")
    (d / "manifest.json").unlink(missing_ok=True)   # the outputs below are about to change
    rows: list[tuple[str, str]] = []

    targets = dock.read_targets(layout)
    labels, unlabelled = label_targets(layout, targets)

    lib = library_path(layout)
    counts = {"panel_targets": len(targets), "labelled": len(labels),
              "unlabelled": len(unlabelled), "failed": 0}
    try:
        if not labels:
            rows.append((DIRNAME, NO_LABELS))
            counts["failed"] += 1
            _write_labels(d, labels, unlabelled, {})
            return _finish(layout, args, d, counts, rows)
        chem: dict = {}
        bad = write_control_library(
            labels, lib, provenance=chem,
            ccd_cache=None if getattr(args, "no_ccd", False)
            else layout.run_dir / CCD_CACHE)
        counts["ligands_from_ccd"] = sum(1 for v in chem.values() if v == "ccd")
        counts["ligands_from_perception"] = sum(1 for v in chem.values() if v != "ccd")
        # a ligand whose chemistry was GUESSED is not a failure, but it is the known cause
        # of a wrong record that still docks, so it is named where failures are read
        for lid, why in sorted(chem.items()):
            if why != "ccd":
                rows.append((lid, f"chemistry perceived from geometry, not the CCD: {why}"))
        rows.extend(bad)
        counts["failed"] += len(bad)
        dropped = dict(bad)
        # labels.csv is written AFTER the conversion, so `Redocked` is what was actually
        # docked rather than what was labelled.
        _write_labels(d, labels, unlabelled, dropped)
        labels = [lab for lab in labels if lab.ligand_id not in dropped]
        counts["ligands"] = len(labels)
        if not labels:
            rows.append((DIRNAME, "every labelled ligand failed SDF conversion"))
            counts["failed"] += 1
            return _finish(layout, args, d, counts, rows)

        dargs = dock_args(args)
        clayout = ControlLayout(layout.run_dir)
        # The engine is needed only for draws that are still OUTSTANDING. Once a GPU host's
        # bundle has been merged, every replicate is on disk and there is nothing left to
        # execute -- so demanding an engine unconditionally is what stranded the control on
        # a GPU-less host: it prepared, exported and merged, and then refused to record the
        # finished docking it already held on disk.
        outstanding = dock.units(clayout, dargs, library=lib).count
        # The library is written by now, so a host with no engine can still prepare the
        # control and hand the docking to a GPU elsewhere. Stopping here with a message
        # beats raising: the co-crystal SDF and labels.csv are the inputs
        # `dock-export --control` needs, and they are already on disk.
        if outstanding:
            try:
                dock.require_engine_host(dargs)
            except Exception as exc:
                progress.note(
                    f"control: prepared {len(labels)} co-crystal ligand(s) and wrote "
                    f"{lib.name}, but this host cannot run the engine: {exc} "
                    f"Export the control's docking instead: `polyphar dock-export "
                    f"--control`, work the bundle where the GPU is, `polyphar dock-merge "
                    f"--control`, then run `polyphar control` again to record the "
                    f"finished docking.")
                counts["prepared_only"] = True
                return _finish(layout, args, d, counts, rows)
        # execute= only when there is something to draw: with nothing outstanding this is
        # the same no-op merge-style call `dock-merge` makes, and it must not require a GPU.
        dock_counts = dock.run(clayout, dargs, progress, library=lib,
                               execute=bool(outstanding))
        counts.update({f"dock_{k}": v for k, v in dock_counts.items()})
        # dock's failures are the CONTROL's failures: folded in only as `dock_*` they are
        # invisible to cli.flagged(), so a control whose receptors would not prepare exits
        # 0 and `run`'s summary never flags it, while `dock` exits 3 for the same thing.
        counts["failed"] += int(dock_counts.get("failed", 0) or 0)
        counts["incomplete_targets"] = int(dock_counts.get("incomplete_targets", 0) or 0)

        # The stage stops here: judging these draws -- self-recovery rank, redocking RMSD,
        # library percentile at home, the verdict -- is analysis, and the analysis repo
        # reads 08_control/docking and labels.csv for it.
        return _finish(layout, args, d, counts, rows)
    finally:
        for item, reason in rows:
            append_failure(d, item, STAGE, reason)


NO_LABELS = ("no panel target carries a co-crystal ligand, so no positive control can be "
             "produced; nothing is docked, and an analysis that has no control draws to "
             "read must report its result as uninterpretable, which is the correct "
             "outcome -- a control that was not run is not a control that passed")


def _write_labels(d: Path, labels, unlabelled, dropped: dict) -> None:
    """labels.csv: one row per panel target, labelled first, then the ones with no label
    and the reason -- which is itself the useful half, because "no co-crystal ligand" is
    not "not druggable" (see CAVEAT)."""
    _write_csv(d / "labels.csv", LABEL_COLUMNS,
               [{"Target": lab.target, "UniProt_ID": lab.accession,
                 "Pocket": lab.pocket_rel, "Ligand_ID": lab.ligand_id,
                 "Ligand": lab.resname, "Chain": lab.chain, "Residue": lab.residue,
                 "Heavy_Atoms": lab.heavy_atoms, "Contact_Fraction": round(lab.contact, 4),
                 "Redocked": lab.ligand_id not in dropped,
                 "Reason": dropped.get(lab.ligand_id, "")} for lab in labels]
               + [{"Target": t, "Redocked": False, "Reason": why}
                  for t, why in unlabelled])


def _finish(layout, args, d: Path, counts: dict, rows) -> dict:
    """Write the manifest (last = done).

    The readouts and the verdict moved to the analysis repo, so this stage no longer writes
    `positive_control.json`, `summary.md`, `self_rank.csv`, `pose_in_pocket.csv` or
    `library_percentile.csv`. It does not delete them either: on a finished run those files
    are the ONLY copy of readouts computed from draws that cost GPU-days, and the analysis
    repo reads 08_control/ as an input. Deleting them here would destroy data this stage
    cannot regenerate.

    A stale readout cannot be mistaken for a current one: this manifest records
    `readouts: "moved-to-analysis-repo"`, so a reader can tell that any readout file beside
    it predates the split and must be recomputed from the draws rather than trusted."""
    write_manifest(d, STAGE,
                   args={"nprocs": args.nprocs,
                         "control_replicates": int(getattr(args, "control_replicates", None)
                                                   or DEFAULT_REPLICATES),
                         "engine": dock.engine_name(args)},
                   inputs=[p for p in (layout.final_targets_csv, library_path(layout))
                           if p.is_file()],
                   versions={"openbabel": dock._openbabel_version()},
                   counts=counts, timing={},
                   extra={"fingerprint": fingerprint(layout, args),
                          "caveat": CAVEAT,
                          "readouts": "moved-to-analysis-repo",
                          "outputs": sorted(p.name for p in d.glob("*")
                                            if p.is_file() and p.name != "manifest.json")})
    return counts
