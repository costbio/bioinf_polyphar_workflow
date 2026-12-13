"""`polyphar control`: the positive control's DATA, i.e. the co-crystal label, the ligand
library and the redocking of it against the whole panel.

Judging those draws (self-rank, redocking RMSD, library percentile at home, the verdict)
is analysis and lives in the analysis repo, so nothing here tests it. The labelling and
the path validation are tested on constructed inputs with no engine and no Open Babel, so
they run in any environment. The end-to-end stage test needs Open Babel (the co-crystal
SDF) and uses tests/fixtures/fake_smina_posed, a stub that writes poses with coordinates.
"""

import csv
import json
import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest

from polyphar.common import RunLayout
from polyphar import ccd
from polyphar.stages import control

FIX = Path(__file__).parent / "fixtures"
RECEPTOR = FIX / "dock_2mjw" / "2mjw_A.pdb"
POCKET = FIX / "dock_2mjw" / "P25815_2mjw_A.pdb_res_P_1.pdb"
AF_MODEL = FIX / "dock_af" / "AF-P01350-F1.pdb"
FAKE_POSED = FIX / "fake_smina_posed"


class Prog:
    def __init__(self):
        self.calls = []
        self.notes = []

    def advance(self, n=1, size=None):
        self.calls.append(n)

    def note(self, message):
        # control calls this when the host cannot reach an engine: it prepares the library
        # and hands the docking elsewhere. The real Progress logs and pushes it.
        self.notes.append(message)


def _args(**kw):
    base = dict(nprocs=2, seed=42, control_replicates=1, threads_per_job=1,
                unit_timeout=600, engine="smina", search_mode=None, batch_size=None,
                dry_run=False, no_notify=True)
    base.update(kw)
    return SimpleNamespace(**base)


def test_the_best_pose_is_chosen_on_score_not_on_record_order(tmp_path):
    sdf = tmp_path / "poses.sdf"
    def rec(lid, score, x):
        return (f"EDRUG3D_{lid}\n t\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
                f"{x:10.4f}{0.0:10.4f}{0.0:10.4f} C   0  0  0  0  0  0\nM  END\n"
                f"> <minimizedAffinity>\n{score}\n\n$$$$\n")
    sdf.write_text(rec("L1", -1.0, 50.0) + rec("L1", -7.0, 1.0))
    best = control.best_poses(sdf, "minimizedAffinity")
    assert best["L1"][0] == -7.0
    assert best["L1"][1] == [(1.0, 0.0, 0.0, "C")]
    assert best["L1"][2] == ""


# --- labelling ------------------------------------------------------------------------------

def _pdb(lines):
    return "\n".join(lines) + "\nEND\n"


def _het(resn, chain, num, coords, serial=1):
    return [f"HETATM{serial + i:5d}  C{i:<2} {resn:>3} {chain}{int(num):4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C"
            for i, (x, y, z) in enumerate(coords)]


def test_solvent_ions_and_small_fragments_are_not_a_co_crystal_label(tmp_path):
    """rg_calibrate.py's SKIP list and the 12-60 heavy-atom window, unchanged: a glycerol,
    a zinc and a 3-atom fragment are not evidence of a drug-binding site."""
    coords = [(float(i) * 0.5, 0.0, 0.0) for i in range(20)]
    chain = tmp_path / "chain.pdb"
    chain.write_text(_pdb(_het("GOL", "A", 1, coords)
                          + _het("ZN", "A", 2, coords[:1], serial=100)
                          + _het("FRG", "A", 3, coords[:3], serial=200)))
    groups = control.het_groups(chain)
    assert ("GOL", "A", "1") not in groups and ("ZN", "A", "2") not in groups
    assert ("FRG", "A", "3") in groups        # not solvent, but too small for the window
    sized = {k: v for k, v in groups.items()
             if control.MIN_HEAVY <= len(v) <= control.MAX_HEAVY}
    assert sized == {}


def test_a_ligand_in_the_pocket_is_labelled_and_one_beside_it_is_not(tmp_path):
    """The label is the contact criterion, not proximity to the file: 70% of the ligand's
    heavy atoms within 4.5 A of the pocket lining."""
    lining = [(float(i), 0.0, 0.0) for i in range(15)]
    inside = [(float(i), 1.0, 0.0) for i in range(14)]        # all within 4.5 A
    far = [(float(i), 40.0, 0.0) for i in range(14)]
    assert control.contact_fraction(inside, lining) == 1.0
    assert control.contact_fraction(far, lining) == 0.0
    assert control.contact_fraction(inside[:4] + far[:10], lining) == pytest.approx(4 / 14)


def test_alphafold_targets_carry_no_co_crystal_label(tmp_path):
    layout = RunLayout(tmp_path)
    from polyphar.stages import dock

    t = dock.Target("AF-P01350-F1_P_1", tmp_path / "x", tmp_path / "y",
                    "02_structures/P01350/AF-P01350-F1.pdb",
                    "04_pockets/P01350/p.pdb", alphafold=True)
    assert control.chain_pdb_of(layout, t) is None
    label, why = control.label_target(layout, t)
    assert label is None and "AlphaFold" in why


def test_the_extracted_chain_is_found_through_receptor_path_not_the_pocket_name(tmp_path):
    """A chimeric chain's pocket file is `<accession>_<stem>_res_P_1.pdb`, so splitting the
    pocket name on `_res_P` yields `<accession>_<stem>` and looks for a chain file that does
    not exist (rg_calibrate.py does this and silently finds no ligand). Receptor_Path does
    not have the problem, and it is also spelling-independent across DoGSite tools."""
    from polyphar.stages import dock

    layout = RunLayout(tmp_path)
    t = dock.Target("2mjw_A_P_1", tmp_path / "r", tmp_path / "p",
                    "03_pdbfixer/P25815/2mjw_A.pdb",
                    "04_pockets/P25815/P25815_2mjw_A_res_P_1.pdb", alphafold=False)
    assert control.chain_pdb_of(layout, t) == tmp_path / "02_structures/P25815/2mjw_A.pdb"


# --- the stage ---------------------------------------------------------------------------

def _co_crystal_chain(src: Path, pocket: Path, dst: Path, n_atoms: int = 16) -> None:
    """`src` with a drug-like HETATM ligand planted at the centroid of `pocket`."""
    xyz = control.pocket_atoms(pocket)
    c = control.centroid(xyz)
    # a compact cluster at the cavity centre: every atom is within 4.5 A of the lining
    coords = [(c[0] + (i % 4) * 0.6 - 0.9, c[1] + (i // 4) * 0.6 - 0.9, c[2])
              for i in range(n_atoms)]
    body = [l for l in src.read_text().splitlines() if not l.startswith("END")]
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(_pdb(body + _het("LIG", "A", 900, coords, serial=9000)))


def test_pdbfixer_leaves_the_extracted_chains_coordinates_where_they_are(tmp_path):
    """The assumption the whole stage rests on: the co-crystal ligand is read from the
    EXTRACTED CHAIN (02_structures) and the pocket from DoGSiteScorer output made from the
    PDBFIXER chain, so the two must share a frame. pockets.py's `_author_atoms`/`_lookup`
    allow 0.001 A for it; here it is measured, and the tolerance is never even exercised --
    every heavy atom comes back byte-identical in the PDB's 3 decimals."""
    pytest.importorskip("pdbfixer", reason="pdbfixer not importable")
    from polyphar.stages.fix import fix_one

    src = tmp_path / "st" / "P25815" / "2mjw_A.pdb"
    src.parent.mkdir(parents=True)
    shutil.copyfile(RECEPTOR, src)
    fix_one(src, tmp_path / "st", tmp_path / "out")

    def heavy(p):
        """(residue, atom name, x, y, z) per heavy atom of the first model, in file
        order. NOT a set of coordinate triples: `set(before) <= set(after)` is containment,
        which two different atoms at the same position would satisfy and which says nothing
        about any particular atom. This is a per-atom identity check."""
        out = []
        for line in p.read_text().splitlines():
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")) and control._is_heavy(line):
                out.append((line[17:20].strip(), line[22:27].strip(), line[12:16].strip(),
                            line[30:38], line[38:46], line[46:54]))
        return out

    before, after = heavy(src), heavy(tmp_path / "out" / "P25815" / "2mjw_A.pdb")
    assert before, "the fixture has no heavy atoms"
    assert len(before) == 788
    # every atom, in order, byte-identical in the PDB's 3 decimals: the 0.001 A tolerance
    # pockets.py allows is never exercised.
    assert before == after
    # Measured the same way out of tree on 2mjw_B (not a fixture: 1.1 MB): all 719 heavy
    # atoms of its first model come back identically, but only once the CHAIN ID is
    # ignored -- pdbfixer renames the chain, and it collapses this NMR entry's 10 models to
    # the first. Neither matters here (the pocket and the ligand are read from the same
    # first model, and the chain ID is not part of any coordinate), but a comparison that
    # includes the chain ID will fail on B and must not be written.


@pytest.mark.openbabel
def test_the_ligand_sdf_does_not_carry_open_babels_clock(tmp_path):
    """Open Babel stamps the molblock's program line with MMDDYYHHmm. Left in, the control
    library's sha256 changes at every minute boundary, which changes dock's unit keys and
    re-docks the whole control on a rerun that happens to cross one."""
    lines = [f"HETATM{9000 + i:5d}  C{i:<2} LIG A 900    {i * 1.4:8.3f}{0.0:8.3f}"
             f"{0.0:8.3f}  1.00  0.00           C" for i in range(14)]
    rec = control.ligand_record(lines, "ID1", "LIG")
    assert "OpenBabel" not in rec
    assert rec.split("\n")[1] == control.PROGRAM_LINE
    assert rec == control.ligand_record(lines, "ID1", "LIG")


@pytest.fixture
def run_folder(tmp_path, monkeypatch):
    """A run folder with one experimental target carrying a planted co-crystal ligand and
    one AlphaFold target that cannot carry one."""
    import pandas as pd

    monkeypatch.setenv("SMINA_BIN", str(FAKE_POSED))
    monkeypatch.setenv("FAKE_POSE_BEST_RECEPTOR", "2mjw")
    # echo mode: the pose is the input ligand's own atom block, which is what a real engine
    # returns and the only thing a redocking RMSD can be computed against.
    monkeypatch.setenv("FAKE_POSE_ECHO", "1")
    monkeypatch.delenv("FAKE_POSE_RMSD", raising=False)
    monkeypatch.delenv("FAKE_POSE_OUTSIDE_IDS", raising=False)
    monkeypatch.delenv("FAKE_POSE_STRONG_IDS", raising=False)
    run = tmp_path / "run"
    layout = RunLayout(run)
    for rel, src in {"03_pdbfixer/P25815/2mjw_A.pdb": RECEPTOR,
                     "04_pockets/P25815/P25815_2mjw_A.pdb_res_P_1.pdb": POCKET,
                     "02_structures/P01350/AF-P01350-F1.pdb": AF_MODEL,
                     "04_pockets/P01350/AF-P01350-F1.pdb_res_P_1.pdb": POCKET}.items():
        (run / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, run / rel)
    _co_crystal_chain(RECEPTOR, POCKET, run / "02_structures/P25815/2mjw_A.pdb")
    layout.targets.mkdir(parents=True)
    pd.DataFrame({
        "Node": ["n1", "n2"], "UniProt_ID": ["P25815", "P01350"],
        "Gene_Name": ["S100P", "GAST"], "Organism": ["Homo sapiens"] * 2,
        "Structure_ID": ["2mjw", "AF-P01350-F1"], "Similarity": [1.0, 0.8],
        "Protein": ["2mjw_A", "AF-P01350-F1"], "Chain": ["A", "A"],
        "Pocket": ["P_1", "P_1"],
        "Pocket_Path": ["04_pockets/P25815/P25815_2mjw_A.pdb_res_P_1.pdb",
                        "04_pockets/P01350/AF-P01350-F1.pdb_res_P_1.pdb"],
        "Receptor_Path": ["03_pdbfixer/P25815/2mjw_A.pdb",
                          "02_structures/P01350/AF-P01350-F1.pdb"],
        "Is_Hub": [True, False]}).to_csv(layout.final_targets_csv, index=False)
    # a source library, so `dock._raw_library_path` resolves for the production layout
    # the control's own docking is compared against by an analysis
    layout.inputs.mkdir(parents=True, exist_ok=True)
    (layout.inputs / "e-Drug3D_2083.sdf").write_text("".join(
        f"MOL{i}\n  test\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
        f"    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\n"
        f"> <ID>\n{i + 1}\n\n> <name>\ndrug{i}\n\n$$$$\n" for i in range(12)))
    return layout


def test_labels_only_the_experimental_target(run_folder):
    from polyphar.stages import dock

    layout = run_folder
    labels, unlabelled = control.label_targets(layout, dock.read_targets(layout))
    assert [l.target for l in labels] == ["2mjw_A_P_1"]
    assert labels[0].resname == "LIG" and labels[0].heavy_atoms == 16
    assert labels[0].contact == 1.0
    assert [t for t, _ in unlabelled] == ["AF-P01350-F1_P_1"]


@pytest.mark.openbabel
def test_the_stage_redocks_the_label_against_the_whole_panel(run_folder):
    layout = run_folder
    counts = control.run(layout, _args(), Prog())
    d = control.stage_dir(layout)

    assert counts["labelled"] == 1 and counts["ligands"] == 1
    assert counts["panel_targets"] == 2

    # the docking went to 08_control/docking, NOT to 07_docking
    assert (d / "docking" / "manifest.json").is_file()
    assert not layout.docking.exists()
    assert (layout.run_dir / control.LIBRARY).is_file()
    # one per-target summary and one poses.sdf per panel target: the whole panel, not only
    # the home target. These are what an analysis reads.
    for target in ("2mjw_A_P_1", "AF-P01350-F1_P_1"):
        assert (d / "docking" / f"df_results_{target}.csv").is_file()
        assert (d / "docking" / target / "poses.sdf").is_file()

    rows = list(csv.DictReader((d / "labels.csv").open()))
    assert [r["Target"] for r in rows] == ["2mjw_A_P_1", "AF-P01350-F1_P_1"]
    assert rows[0]["Redocked"] == "True" and rows[1]["Redocked"] == "False"

    # the stage WRITES no readout and no verdict: those moved to the analysis repo
    assert not (layout.run_dir / "inputs/positive_control.json").exists()
    for gone in ("positive_control.json", "summary.md", "self_rank.csv",
                 "pose_in_pocket.csv", "library_percentile.csv"):
        assert not (d / gone).exists()
    # and it says so in the manifest, so a reader can date any readout found beside it
    manifest = json.loads((d / "manifest.json").read_text())
    assert manifest["readouts"] == "moved-to-analysis-repo"
    assert (d / "manifest.json").is_file()    # written last


@pytest.mark.openbabel
def test_resume_reports_zero_units_and_rewrites_nothing(run_folder):
    layout = run_folder
    args = _args()
    assert control.units(layout, args).count > 0
    control.run(layout, args, Prog())
    assert control.units(layout, args).count == 0

    d = control.stage_dir(layout)
    before = {p.name: p.read_bytes() for p in d.glob("*") if p.is_file()}
    prog = Prog()
    counts = control.run(layout, args, prog)
    assert prog.calls == []                   # nothing was docked again
    assert counts["ligands"] == 1              # the finished counts come back
    assert {p.name: p.read_bytes() for p in d.glob("*") if p.is_file()} == before


@pytest.mark.openbabel
def test_nprocs_does_not_change_the_result(run_folder, tmp_path):
    import os

    def outputs(run: Path) -> dict:
        d = control.stage_dir(RunLayout(run))
        return {"labels": (d / "labels.csv").read_text(),
                "library": (run / control.LIBRARY).read_bytes(),
                "scores": sorted((p.name, p.read_text())
                                 for p in (d / "docking").glob("df_results_*.csv"))}

    layout = run_folder
    control.run(layout, _args(nprocs=1), Prog())
    one = outputs(layout.run_dir)

    other = tmp_path / "run4"
    shutil.copytree(layout.run_dir, other)
    for stale in (control.stage_dir(RunLayout(other)),):
        shutil.rmtree(stale)
    os.remove(other / control.LIBRARY)
    control.run(RunLayout(other), _args(nprocs=4), Prog())
    assert outputs(other) == one


@pytest.mark.openbabel
def test_a_panel_with_no_co_crystal_ligand_writes_no_passing_control(run_folder):
    """A control that cannot be produced must not leave behind something an analysis can
    read as a pass: no control draws and no JSON at all, which is the truth."""
    layout = run_folder
    (layout.run_dir / "02_structures/P25815/2mjw_A.pdb").write_text(
        RECEPTOR.read_text())                 # the planted ligand is gone
    counts = control.run(layout, _args(), Prog())
    assert counts["labelled"] == 0 and counts["failed"] == 1
    assert not (layout.run_dir / "inputs/positive_control.json").exists()
    failed = (control.stage_dir(layout) / "failed.tsv").read_text()
    assert "not a control that passed" in failed


@pytest.mark.openbabel
def test_a_readout_from_an_earlier_version_is_never_destroyed(run_folder):
    """The readouts moved to the analysis repo, so this stage does not write them -- and it
    must not DELETE them either. On a finished run those files are the only copy of
    readouts computed from draws that cost GPU-days, and the analysis repo reads
    08_control/ as an input. An earlier revision of the split unlinked them here, which
    silently destroyed the real run's positive control.

    Staleness is handled by dating, not deleting: the manifest records that this stage no
    longer produces readouts."""
    layout = run_folder
    installed = layout.run_dir / "inputs/positive_control.json"
    installed.parent.mkdir(parents=True, exist_ok=True)
    installed.write_text('{"median_self_rank_percentile": 0.0295}')
    d = control.stage_dir(layout)
    d.mkdir(parents=True, exist_ok=True)
    (d / "positive_control.json").write_text('{"median_self_rank_percentile": 0.0295}')
    (d / "summary.md").write_text("# an earlier verdict\n")
    (d / "self_rank.csv").write_text("Target,SelfRankPercentile\n")
    control.run(layout, _args(), Prog())
    assert json.loads(installed.read_text())["median_self_rank_percentile"] == 0.0295
    assert json.loads((d / "positive_control.json").read_text())[
        "median_self_rank_percentile"] == 0.0295
    assert (d / "summary.md").read_text() == "# an earlier verdict\n"
    assert (d / "self_rank.csv").is_file()
    assert json.loads((d / "manifest.json").read_text())[
        "readouts"] == "moved-to-analysis-repo"


# --- wiring -------------------------------------------------------------------------------

def test_control_is_the_stage_after_dock():
    """It must be in ORDER, or `polyphar run --to control` could not reach it."""
    from polyphar.benchmark import ORDER, STAGE_DIRS

    assert ORDER.index("dock") < ORDER.index("control")
    assert ORDER[-1] == "control"
    assert STAGE_DIRS["control"] == control.DIRNAME


def test_control_is_a_cli_subcommand_with_docks_engine_options():
    from polyphar.cli import build_parser

    args = build_parser().parse_args(["control", "--run-dir", "/tmp/x", "--engine", "smina",
                                      "--control-replicates", "2", "--seed", "7"])
    assert args.control_replicates == 2 and args.seed == 7
    assert control.dock_args(args).replicates == 2


def test_run_merges_dock_and_control_options_without_a_clash():
    """`polyphar run` refuses two stages that define one option differently; control shares
    dock's engine options by calling the same code, so the merge must succeed."""
    from polyphar.cli import build_parser

    args = build_parser().parse_args(["run", "--run-dir", "/tmp/x", "--to", "control"])
    assert args.replicates == 3 and args.control_replicates == 1

def test_the_control_estimate_uses_docks_calibrated_rate():
    from polyphar.eta import CALIBRATION_ALIAS

    assert CALIBRATION_ALIAS["control"] == "dock"


def test_the_control_forces_replicate_zero_poses():
    """A redocking RMSD is measured on replicate 0's poses, so the pose policy is not the
    caller's to lower."""
    from polyphar.stages import dock

    assert control.dock_args(_args(poses="none")).poses == dock.POSES_FIRST


# --- P8: one physical ligand, one label ---------------------------------------------------

def test_a_ligand_filling_a_pocket_and_its_subpocket_is_counted_once(run_folder):
    """DoGSiteScorer reports nested subpockets, and a ligand in a parent pocket usually
    also fills its subpocket. Keyed on the TARGET, that one molecule produced two ligand
    IDs, two SDF records and two self-ranks -- n inflated with nothing added."""
    import pandas as pd
    from polyphar.stages import dock

    layout = run_folder
    sub = "04_pockets/P25815/P25815_2mjw_A.pdb_res_P_1_1.pdb"
    shutil.copyfile(layout.run_dir / "04_pockets/P25815/P25815_2mjw_A.pdb_res_P_1.pdb",
                    layout.run_dir / sub)
    df = pd.read_csv(layout.final_targets_csv)
    extra = df.iloc[[0]].copy()
    extra["Pocket"] = "P_1_1"
    extra["Pocket_Path"] = sub
    pd.concat([df, extra]).to_csv(layout.final_targets_csv, index=False)

    targets = dock.read_targets(layout)
    assert len(targets) == 3
    labels, unlabelled = control.label_targets(layout, targets)
    assert len(labels) == 1, [l.ligand_id for l in labels]
    assert {t for t, _ in unlabelled} == {"AF-P01350-F1_P_1", "2mjw_A_P_1_1"}
    assert any("counted once" in why for _t, why in unlabelled)


# --- P7: wiring ------------------------------------------------------------------------------

@pytest.mark.openbabel
def test_the_control_reports_its_own_docking_failures(run_folder):
    """Folded in only as `dock_*`, a failed control docking was invisible to
    cli.flagged(): the stage exited 0 while `dock` exits 3 for the same condition."""
    from polyphar import cli

    layout = run_folder
    # a receptor that cannot be prepared: the target's own file is gone
    (layout.run_dir / "03_pdbfixer/P25815/2mjw_A.pdb").write_text("not a pdb\n")
    counts = control.run(layout, _args(), Prog())
    # dock reports the broken receptor as an incomplete target; whatever it calls it,
    # the count has to reach a FLAG_KEY at the top level of the control's own counts.
    assert counts["dock_incomplete_targets"] > 0
    assert counts["incomplete_targets"] >= counts["dock_incomplete_targets"]
    assert counts["failed"] >= counts.get("dock_failed", 0)
    assert cli.flagged(counts), counts
    assert any(k in cli.FLAG_KEYS for k in counts if counts.get(k))


def test_the_control_estimate_uses_docks_engine_and_docks_slot_count(monkeypatch, tmp_path):
    """control IS dock: same engine, same units. Left out of the per-engine branch it fell
    through to `calib.cost("dock", None)` -- which accepts a dock entry measured with ANY
    engine -- and to the engine-blind parallel-efficiency table, so it printed
    "calibrated, 8 slots" for a Uni-Dock run the dock row correctly called uncalibrated,
    and halved it again at --nprocs 16."""
    from polyphar import benchmark
    from polyphar.eta import Calibration

    monkeypatch.setattr(benchmark, "bench_engine", lambda: "unidock")
    calib = Calibration(tmp_path / "calibration.json",
                        {"dock": {"seconds_per_unit": 1.0, "tool": "smina",
                                  "n_observations": 1}})
    units = {"dock": 100, "control": 100}
    seen = {}

    def fake_estimate(stage, u, nprocs, c, pe, *, threads_per_job=1, tool=None, slots=None):
        seen[stage] = (tool, slots)
        from polyphar.eta import Estimate

        return Estimate(None, "uncalibrated")

    monkeypatch.setattr("polyphar.eta.estimate_stage", fake_estimate)
    from polyphar.common import WorkUnits

    monkeypatch.setattr(benchmark, "projected_units",
                        lambda stage, s: WorkUnits(units.get(stage, 1), "ligands"))
    monkeypatch.setattr(benchmark, "completed", lambda layout: list(benchmark.ORDER[:-3]))
    rows, _obs = benchmark.estimate_rows(RunLayout(tmp_path), 16, calib)
    assert seen["control"] == seen["dock"], seen
    assert seen["control"][0] is not None       # the engine, not None


def test_the_recalibrate_hint_names_a_stage_benchmark_accepts():
    from polyphar.eta import CALIBRATION_ALIAS, RECALIBRATE_HINT
    from polyphar.benchmark import BENCH_STAGES

    for stage, alias in CALIBRATION_ALIAS.items():
        hint = RECALIBRATE_HINT.get(stage, "polyphar benchmark --stages {stage}")
        named = hint.format(tool="smina", stage=stage).rsplit(" ", 1)[-1]
        assert named in BENCH_STAGES, f"{stage}: `{hint}` names {named!r}"


def test_the_control_rate_is_written_where_the_estimate_reads_it(tmp_path, monkeypatch):
    """`estimate_stage` reads CALIBRATION_ALIAS[stage]; Progress.done used to write under
    the stage's own name, so control's measured rate was stored and never read."""
    from polyphar.eta import CALIBRATION_ALIAS, Calibration, Estimate, Progress

    monkeypatch.setenv("POLYPHAR_HOME", str(tmp_path))
    calib = Calibration(tmp_path / "calibration.json", {})
    prog = Progress("control", 10, Estimate(1.0, "x"), lambda *a, **k: None,
                    calib=calib, slots=1.0, log_path=tmp_path / "l.log")
    prog.advance(10)
    prog.done({})
    assert calib.cost(CALIBRATION_ALIAS["control"], None) is not None
    assert calib.cost("control", None) is None


def test_the_control_unit_basis_matches_docks():
    """control borrows dock's calibration entry, and the basis is printed next to it."""
    from polyphar.benchmark import PRIORS, projected_units

    assert (projected_units("control", PRIORS).cost_basis
            == projected_units("dock", PRIORS).cost_basis == "ligands")


def test_the_gpu_stop_note_does_not_advise_a_tool_that_does_not_exist():
    """`_finish` puts the note FIRST in the Pushover message, so a control-specific stop
    followed by "run dock-export / dock-worker / dock-merge" contradicted itself."""
    import inspect

    from polyphar.stages import run as run_stage

    src = inspect.getsource(run_stage._run_stages)
    assert 'if name == "dock" else' in src
    assert "dock-export / dock-worker / dock-merge" in src
    # the advice is dock's only on dock's branch; control gets its own sentence
    note_block = src[src.index("note = ("):src.index("_finish(layout, rows, notifier,\n"
                                                     "                f\"run stopped")]
    assert "--engine smina" in note_block


@pytest.mark.openbabel
def test_a_host_with_no_engine_prepares_the_library_and_stops(run_folder, monkeypatch):
    """The GPU-less host's whole path through this stage.

    POSEIDON holds the run folders and has no GPU, so this is the ONLY way `control`
    ever starts there: write the co-crystal library, say so, and stop -- leaving exactly
    the input `dock-export --control` needs.

    It had never run. `run._gpu_stop` refused `control` in preflight, so this branch was
    unreachable and the `progress.note` call inside it raised AttributeError the first
    time it was allowed to execute. Nothing covered it, so nothing caught that.
    """
    from polyphar.stages import dock
    from polyphar.stages import dock_unidock as unidock

    layout = run_folder
    monkeypatch.setattr(unidock, "gpu_model", lambda: None)
    monkeypatch.setattr(dock, "require_engine_host",
                        lambda a: (_ for _ in ()).throw(RuntimeError("no CUDA GPU found")))

    prog = Prog()
    counts = control.run(layout, _args(engine="unidock"), prog)

    # the library is on disk -- without it `dock-export --control` refuses
    lib = control.library_path(layout)
    assert lib.is_file() and lib.stat().st_size > 0
    assert counts.get("prepared_only") is True
    assert counts["ligands"] >= 1

    # it told the operator what to do next, and named the tool that actually exists
    assert prog.notes, "the stage stopped silently"
    said = " ".join(prog.notes)
    assert "dock-export --control" in said and lib.name in said

    # and it wrote no verdict of its own for an analysis to read
    assert not (layout.run_dir / "inputs/positive_control.json").exists()


CCD_CIF = """data_XYZ
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
XYZ "N1'" N 1
XYZ C1    C 0
XYZ O1    O -1
XYZ H1    H 0
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
XYZ "N1'" C1 SING
XYZ C1    O1 DOUB
XYZ "N1'" H1 SING
#
"""


def _ccd_het(name, element, x, resname="XYZ"):
    """One HETATM line for the CCD tests (the module's own `_het` is a different helper)."""
    return (f"HETATM    1 {name:<4s}{resname:>4s} A 401    "
            f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00          {element:>2s}")


def test_the_ccd_supplies_bond_orders_and_formal_charges_perception_guesses():
    """The whole point: a four-valent N is legal only because the CCD says it is charged.

    Perception from geometry emitted it NEUTRAL, which RDKit refuses outright ("Explicit
    valence for atom # 0 N, 4") and Uni-Dock logs as "invalid mol" -- 7 of net1's 33
    co-crystal ligands were lost that way, with no record in the control at all."""
    comp = ccd.parse(CCD_CIF, "XYZ")
    assert comp.atoms == {"N1'": ("N", 1), "C1": ("C", 0), "O1": ("O", -1)}  # H dropped
    assert ("C1", "O1", 2) in comp.bonds                 # DOUB -> order 2
    assert all(len(b) == 3 for b in comp.bonds)
    assert not any("H1" in (a, b) for a, b, _o in comp.bonds)   # no bond to a hydrogen

    lines = [_ccd_het("N1'", "N", 0.0), _ccd_het("C1", "C", 1.5), _ccd_het("O1", "O", 3.0)]
    rec = control.ligand_record_ccd(lines, "LIG1", "XYZ", comp)
    assert rec.splitlines()[0] == "LIG1"
    assert "  3  2  0  0" in rec                          # 3 atoms, 2 bonds
    chg = [l for l in rec.splitlines() if l.startswith("M  CHG")]
    assert len(chg) == 1, chg
    # atom 1 at +1 and atom 3 at -1, and the neutral carbon absent from the block
    assert chg[0].split()[2:] == ["2", "1", "1", "3", "-1"]
    assert rec.rstrip().endswith("$$$$")


def test_a_record_that_does_not_match_the_ccd_is_refused_not_guessed():
    """A wrong record that parses is worse than a missing one: it docks and it scores."""
    comp = ccd.parse(CCD_CIF, "XYZ")
    with pytest.raises(ValueError, match="not in CCD"):
        control.ligand_record_ccd([_ccd_het("ZZ9", "C", 0.0)], "L", "XYZ", comp)
    with pytest.raises(ValueError, match="element disagrees"):
        control.ligand_record_ccd([_ccd_het("C1", "N", 0.0)], "L", "XYZ", comp)
    # O1 is bonded only to C1, so without C1 the modelled atoms are two separate pieces
    with pytest.raises(ValueError, match="not one connected molecule"):
        control.ligand_record_ccd([_ccd_het("N1'", "N", 0.0), _ccd_het("O1", "O", 3.0)],
                                  "L", "XYZ", comp)


@pytest.mark.openbabel
def test_the_library_falls_back_to_perception_and_says_so(run_folder, monkeypatch, tmp_path):
    """A component the CCD cannot supply must still produce a control, and must be NAMED:
    those are precisely the ligands whose chemistry is a guess."""
    from polyphar.stages import dock

    layout = run_folder
    labels, _ = control.label_targets(layout, dock.read_targets(layout))
    assert labels
    monkeypatch.setattr(ccd, "component",
                        lambda *a, **k: (_ for _ in ()).throw(RuntimeError("offline")))
    prov: dict = {}
    bad = control.write_control_library(labels, tmp_path / "lib.sdf",
                                        ccd_cache=tmp_path / "ccd", provenance=prov)
    assert bad == []
    assert prov and all(v.startswith("openbabel (CCD unusable") for v in prov.values())
    assert "offline" in next(iter(prov.values()))
    assert (tmp_path / "lib.sdf").is_file()


@pytest.mark.openbabel
def test_a_prepared_only_manifest_is_not_a_finished_stage(run_folder, monkeypatch):
    """The prepared-only run must not close the stage against the re-run it asks for.

    `_finish` writes a manifest on every path, including the one that stopped before the
    engine, and `_finished` compared only the fingerprint. So the second `polyphar control`
    -- the one the first run's own message instructs the operator to run after merging the
    GPU bundle -- short-circuited and returned the prepared-only counts. On net1 that left
    the stage unfinished with all 475 draws complete on disk.
    """
    from polyphar.stages import dock
    from polyphar.stages import dock_unidock as unidock

    layout = run_folder
    monkeypatch.setattr(unidock, "gpu_model", lambda: None)
    monkeypatch.setattr(dock, "require_engine_host",
                        lambda a: (_ for _ in ()).throw(RuntimeError("no CUDA GPU found")))
    args = _args(engine="unidock")

    counts = control.run(layout, args, Prog())
    assert counts.get("prepared_only") is True
    assert (control.stage_dir(layout) / "manifest.json").is_file()   # it is still written

    # ... but it does not mean done, and the work is still reported as outstanding
    assert control._finished(layout, args) is False
    assert control.units(layout, args).count > 0

    # and `run`'s own gate -- 0 units + a manifest = skipped -- must not close it either.
    # Fixing only _finished moved the skip one layer out instead of removing it: after the
    # merge there are 0 units left, so this hook is the only thing that reaches the
    # finishing pass from `polyphar run`.
    assert control.needs_rerun(layout, args)


@pytest.mark.openbabel
def test_the_stage_finishes_on_a_host_with_no_engine_once_the_draws_exist(
        run_folder, monkeypatch):
    """The second half of the GPU-less path: merge happened, now finish.

    With every replicate recorded there is nothing left to execute, so the engine is
    irrelevant. `control` demanded one anyway, and `dock.run` demanded one again whenever
    execute was true, so the stage prepared, exported and merged and then refused the one
    step it had every input for. This is the whole round trip's last leg.
    """
    from polyphar.stages import dock
    from polyphar.stages import dock_unidock as unidock

    layout = run_folder
    args = _args()
    control.run(layout, args, Prog())          # stands in for export -> worker -> merge
    d = control.stage_dir(layout)
    labels = (d / "labels.csv").read_text()
    lib = control.library_path(layout)
    lib_bytes = lib.read_bytes()

    # back to the state POSEIDON was in: the draws are on disk, the stage is not closed
    (d / "manifest.json").unlink()
    assert (d / "docking" / "manifest.json").is_file()

    # and now the host has no engine at all
    monkeypatch.setattr(unidock, "gpu_model", lambda: None)
    monkeypatch.setattr(dock, "require_engine_host",
                        lambda a: (_ for _ in ()).throw(RuntimeError("no CUDA GPU found")))
    prog = Prog()
    counts = control.run(layout, args, prog)

    assert not counts.get("prepared_only"), "it stopped again with nothing left to dock"
    assert prog.calls == [], "it re-docked draws that were already recorded"
    assert counts["ligands"] == 1 and counts["panel_targets"] == 2
    assert (d / "manifest.json").is_file()
    assert (d / "labels.csv").read_text() == labels
    # the rewrite must not move the library hash, or every recorded unit key would change
    assert lib.read_bytes() == lib_bytes
    # and now that the stage is closed, no rerun is demanded
    assert control.needs_rerun(layout, args) is None


def test_export_and_merge_use_the_controls_replicate_count_not_docks():
    """`--control` substitutes the replicate count too, not just the layout and library.

    dock-export/dock-merge build their parsers from `dock.add_arguments`, whose
    `--replicates` default is 3. The control draws 1 and reads replicate 0 alone, so an
    unfixed export planned three times the units the stage would ever look at -- on net1,
    1425 instead of 475 -- and merge then called every target incomplete until all three
    existed. An explicit `--replicates` must still win, for both views.
    """
    import argparse

    from polyphar.stages import dock, dock_export, dock_merge

    # dock-merge requires --bundle; dock-export does not
    for mod, required in ((dock_export, []), (dock_merge, ["--bundle", "b"])):
        p = argparse.ArgumentParser()
        mod.add_arguments(p)

        def resolve(a):
            # the count is resolved before the library is looked for, so the --control
            # cases legitimately raise once that is done; the assertion is on args
            try:
                dock.control_view(_LayoutStub(), a)
            except FileNotFoundError:
                pass
            return a

        ctl = p.parse_args([*required, "--control"])
        assert ctl.replicates is None, "the parser must defer, not bake in dock's 3"
        assert resolve(ctl).replicates == control.DEFAULT_REPLICATES == 1

        prod = p.parse_args([*required])
        assert resolve(prod).replicates == dock.DEFAULT_REPLICATES == 3

        typed = p.parse_args([*required, "--control", "--replicates", "5"])
        assert resolve(typed).replicates == 5, "an explicit --replicates must survive"


class _LayoutStub:
    """control_view resolves replicates before it touches the layout; for the --control
    branch it then needs a library, which these cases never reach because the assertion is
    on args. run_dir is enough to construct the ControlLayout if it ever does."""
    run_dir = Path(".")

    def __getattr__(self, name):
        raise AssertionError(f"control_view should not need layout.{name} here")
