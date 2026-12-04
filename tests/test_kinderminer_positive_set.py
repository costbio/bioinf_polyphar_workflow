"""Tests for scripts/kinderminer_positive_set.py -- the manuscript's SECOND positive set.

The properties here are the ones the analysis rests on, not implementation detail:
the cutoff is on the KinderMiner p and nothing else; names pass through verbatim so the
stats stage's own case-insensitive match decides membership; a SerialKinderMiner file is
REFUSED because it is target-specific and cannot be reused across a target change;
appending twice cannot silently double a set; and the guideline rows already in the file
survive untouched.
"""
import csv
import importlib.util
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / "scripts" / "kinderminer_positive_set.py"
_spec = importlib.util.spec_from_file_location("kinderminer_positive_set", SCRIPT)
kps = importlib.util.module_from_spec(_spec)
sys.modules["kinderminer_positive_set"] = kps
_spec.loader.exec_module(kps)

HEADER = "A_term\tB_term\tPrediction Score\tp value\tratio\n"


def write_km(path, rows, header=HEADER):
    """rows: (disease, drug, p)."""
    path.write_text(header + "".join(
        f"{d}\t{n}\t1.0\t{p}\t0.1\n" for d, n, p in rows), encoding="utf-8")
    return path


def read_rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_only_drugs_below_alpha_become_members(tmp_path):
    km = write_km(tmp_path / "km.tsv", [
        ("hepatocellular carcinoma", "LENVATINIB", "0.0"),
        ("hepatocellular carcinoma", "SORAFENIB", "0.049"),
        ("hepatocellular carcinoma", "ASPIRIN", "0.05"),      # not strictly below
        ("hepatocellular carcinoma", "PLACEBOL", "0.9"),
    ])
    out = tmp_path / "out.csv"
    assert kps.main(["--km", f"km_hcc={km}", "-o", str(out)]) == 0
    names = {r["name"] for r in read_rows(out)}
    assert names == {"LENVATINIB", "SORAFENIB"}


def test_the_name_is_passed_through_verbatim_not_uppercased(tmp_path):
    """`Lamivudine` is the real mixed-case B_term in kinderminer-3363. The legacy notebook
    joins on `molecule_id.str.upper() == drug_name` and so drops it. Nothing here may
    change the case: `read_positive_sets` matches case-insensitively, and only a verbatim
    name lets `summary.md` name the drug the way the source file spells it."""
    km = write_km(tmp_path / "km.tsv", [("liver cancer", "Lamivudine", "0.001")])
    out = tmp_path / "out.csv"
    assert kps.main(["--km", f"km_hcc={km}", "-o", str(out)]) == 0
    assert [r["name"] for r in read_rows(out)] == ["Lamivudine"]


def test_the_id_column_is_left_empty_so_the_library_resolves_the_name(tmp_path):
    """KinderMiner has no library ID. Inventing one would silently bind the set to a
    library version; an empty ID defers to read_positive_sets, which reports an
    unmatched or ambiguous name instead of dropping it."""
    km = write_km(tmp_path / "km.tsv", [("liver cancer", "LENVATINIB", "0.001")])
    out = tmp_path / "out.csv"
    kps.main(["--km", f"km_hcc={km}", "-o", str(out)])
    assert read_rows(out)[0]["ID"] == ""


def test_the_source_column_carries_the_provenance_the_methods_must_state(tmp_path):
    km = write_km(tmp_path / "km.tsv", [("hepatocellular carcinoma", "LENVATINIB", "1e-9")])
    out = tmp_path / "out.csv"
    kps.main(["--km", f"km_hcc={km}", "-o", str(out)])
    src = read_rows(out)[0]["source"]
    assert "KinderMiner" in src and "hepatocellular carcinoma" in src
    assert "km.tsv" in src, "the file it came from has to be nameable in Methods"
    assert "guideline" in src, "it must not be mistakable for the FDA-approved set"


def test_a_serialkinderminer_file_is_refused_because_it_is_target_specific(tmp_path):
    """SKM's B_term is a GENE and it is computed downstream of the enrichment grid, so it
    is invalidated by a target change. Converting one here would smuggle 2023 targets into
    a v2 run."""
    skm = tmp_path / "skm.tsv"
    skm.write_text("C_term\tB_term\tPrediction Score\tp value\tratio\n"
                   "PACLITAXEL\tPLK1\t0.15\t7.6e-48\t0.001\n", encoding="utf-8")
    with pytest.raises(ValueError, match="SerialKinderMiner"):
        kps.read_kinderminer(skm, 0.05)


def test_a_file_without_the_disease_drug_columns_is_refused(tmp_path):
    bad = tmp_path / "bad.tsv"
    bad.write_text("drug\tpvalue\nLENVATINIB\t0.01\n", encoding="utf-8")
    with pytest.raises(ValueError, match="missing column"):
        kps.read_kinderminer(bad, 0.05)


def test_a_repeated_drug_keeps_its_smallest_p_not_its_last_row(tmp_path):
    """Otherwise membership would depend on row order."""
    km = write_km(tmp_path / "km.tsv", [
        ("liver cancer", "LENVATINIB", "0.001"),
        ("liver cancer", "LENVATINIB", "0.9"),
    ])
    hits, total, _ = kps.read_kinderminer(km, 0.05)
    assert len(hits) == 1 and hits[0][1] == pytest.approx(0.001)
    assert total == 2


def test_append_keeps_the_guideline_rows_and_adds_the_kinderminer_ones(tmp_path):
    existing = tmp_path / "positive_sets.csv"
    existing.write_text(
        "set,ID,name,subgroup,source\n"
        "hcc,1,SORAFENIB,targeted,NCCN 2026\n", encoding="utf-8")
    km = write_km(tmp_path / "km.tsv", [("hepatocellular carcinoma", "ENTECAVIR", "0.001")])
    assert kps.main(["--km", f"km_hcc={km}", "--append", str(existing)]) == 0
    rows = read_rows(existing)
    assert [(r["set"], r["name"]) for r in rows] == [
        ("hcc", "SORAFENIB"), ("km_hcc", "ENTECAVIR")]
    assert rows[0]["subgroup"] == "targeted", "the guideline row must survive intact"


def test_appending_the_same_set_twice_is_refused_rather_than_doubling_it(tmp_path, capsys):
    existing = tmp_path / "positive_sets.csv"
    existing.write_text("set,ID,name,subgroup,source\nhcc,1,SORAFENIB,targeted,NCCN\n",
                        encoding="utf-8")
    km = write_km(tmp_path / "km.tsv", [("hepatocellular carcinoma", "ENTECAVIR", "0.001")])
    assert kps.main(["--km", f"km_hcc={km}", "--append", str(existing)]) == 0
    assert kps.main(["--km", f"km_hcc={km}", "--append", str(existing)]) == 1
    assert len(read_rows(existing)) == 2, "the refused run must not have written anything"
    assert "already has rows" in capsys.readouterr().err


def test_replace_rebuilds_a_set_without_touching_the_others(tmp_path):
    existing = tmp_path / "positive_sets.csv"
    existing.write_text("set,ID,name,subgroup,source\nhcc,1,SORAFENIB,targeted,NCCN\n",
                        encoding="utf-8")
    km = write_km(tmp_path / "km.tsv", [("hepatocellular carcinoma", "ENTECAVIR", "0.001")])
    kps.main(["--km", f"km_hcc={km}", "--append", str(existing)])
    km2 = write_km(tmp_path / "km2.tsv", [("hepatocellular carcinoma", "RIBAVIRIN", "0.002")])
    assert kps.main(["--km", f"km_hcc={km2}", "--append", str(existing), "--replace"]) == 0
    rows = read_rows(existing)
    assert [(r["set"], r["name"]) for r in rows] == [
        ("hcc", "SORAFENIB"), ("km_hcc", "RIBAVIRIN")]


def test_two_km_files_become_two_separate_sets(tmp_path):
    hcc = write_km(tmp_path / "hcc.tsv", [("hepatocellular carcinoma", "LENVATINIB", "0.0")])
    ad = write_km(tmp_path / "ad.tsv", [("Alzheimer's disease", "DONEPEZIL", "0.0")])
    out = tmp_path / "out.csv"
    assert kps.main(["--km", f"km_hcc={hcc}", "--km", f"km_ad={ad}", "-o", str(out)]) == 0
    assert {(r["set"], r["name"]) for r in read_rows(out)} == {
        ("km_hcc", "LENVATINIB"), ("km_ad", "DONEPEZIL")}


def test_an_empty_result_is_an_error_not_an_empty_set(tmp_path, capsys):
    """Mirrors read_positive_sets: an empty positive set is a missing input, not a finding."""
    km = write_km(tmp_path / "km.tsv", [("liver cancer", "PLACEBOL", "0.9")])
    assert kps.main(["--km", f"km_hcc={km}", "-o", str(tmp_path / "out.csv")]) == 1
    assert "no drug reached" in capsys.readouterr().err
