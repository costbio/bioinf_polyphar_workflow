"""Phase 0: what every v2 run folder actually contains, from its own manifests."""
import json, sys, pathlib, glob, collections, re

ROOT = pathlib.Path(sys.argv[1])
STAGES = ["00_ids", "01_uniprot", "02_structures", "03_pdbfixer", "04_pockets",
          "05_similarity", "06_targets", "07_docking", "08_control"]
KEEP = {"targets", "complete", "incomplete_targets", "failed", "ligands", "units",
        "models", "pockets", "ids", "entries", "pairs", "self_pairs",
        "median_self_rank_percentile", "redock_rmsd_success_fraction",
        "library_top_decile_fraction", "pose_in_pocket_fraction",
        "ligands_from_ccd", "ligands_from_perception", "reviewed", "structures"}

def load(p):
    try:
        return json.loads(p.read_text())
    except Exception:
        return None

def failures(d):
    """(rows, mtime, {reason-family: count}) from an append-only failed.tsv."""
    f = d / "failed.tsv"
    if not f.is_file():
        return None
    lines = f.read_text().splitlines()[1:]
    fam = collections.Counter()
    for ln in lines:
        parts = ln.split("\t")
        why = parts[-1] if parts else ""
        why = re.sub(r"[0-9]+", "N", why)            # collapse counts
        why = re.sub(r"[A-Z0-9]{4}_[A-Za-z0-9_]+", "<id>", why)
        fam[why[:90]] += 1
    return {"rows": len(lines),
            "mtime": __import__("datetime").datetime.fromtimestamp(
                f.stat().st_mtime).strftime("%Y-%m-%d %H:%M"),
            "top": fam.most_common(4)}

out = {}
for disease in sorted(p for p in ROOT.iterdir() if p.is_dir()):
    for run in sorted(p for p in disease.iterdir() if p.is_dir()):
        if not any((run / s).is_dir() for s in STAGES):
            continue
        rec = {"stages": {}, "superseded": sorted(
            p.name for p in run.iterdir() if p.name.startswith("superseded"))}
        for s in STAGES:
            d = run / s
            if not d.is_dir():
                continue
            m = load(d / "manifest.json")
            e = {"manifest": m is not None, "failed": failures(d)}
            if m:
                e["ts"] = (m.get("timestamp") or "")[:16]
                e["git"] = (m.get("git_commit") or "")[:8] or "UNKNOWN"
                c = m.get("counts") or {}
                e["counts"] = {k: c[k] for k in c if k in KEEP}
                e["invalidated"] = str(m.get("fingerprint", "")).startswith("invalidated")
            rec["stages"][s] = e
        prov = sorted(glob.glob(str(run / "07_docking" / "*" / "replicates" / "r0.prov.json")))
        if prov:
            d = load(pathlib.Path(prov[0])) or {}
            rec["engine"] = {k: d.get(k) for k in
                             ("engine_version", "settings", "unidock_tools", "gpu_model")}
            rec["n_units_with_prov"] = len(prov)
        out[f"{disease.name}/{run.name}"] = rec
print(json.dumps(out, indent=1, default=str))
