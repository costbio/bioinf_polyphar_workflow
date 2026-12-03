import json, sys
d = json.load(open(sys.argv[1]))
STAGES = ["00_ids", "01_uniprot", "02_structures", "03_pdbfixer", "04_pockets",
          "05_similarity", "06_targets", "07_docking", "08_control"]
PROD = [k for k in d if not any(t in k for t in
        ("_calib", "_exh_", "_variance", "_nummodes", "_diag"))]
EXP = [k for k in d if k not in PROD]

def cell(e):
    if e is None: return "   -"
    if not e.get("manifest"): return "   ?"
    if e.get("invalidated"): return "   X"
    f = (e.get("failed") or {}).get("rows") or 0
    return "  ok" if not f else f"{min(f,9999):>4d}"

for title, keys in (("PRODUCTION", PROD), ("EXPERIMENTS", EXP)):
    print(f"\n### {title}   (cells = rows in that stage's failed.tsv; ok = none)")
    print(f"{'run':24s}" + "".join(f"{s[:2]:>5s}" for s in STAGES) + "   superseded")
    for k in keys:
        v = d[k]
        print(f"{k:24s}" + "".join(cell(v['stages'].get(s)) for s in STAGES)
              + "   " + (",".join(x[:22] for x in v.get("superseded") or []) or "-"))

print("\n\n### per-run detail (production)")
for k in PROD:
    v = d[k]
    eng = v.get("engine") or {}
    print(f"\n{k}")
    for s in STAGES:
        e = v["stages"].get(s)
        if not e: continue
        f = e.get("failed") or {}
        line = f"  {s:14s} {e.get('ts','-'):16s} git {e.get('git','-'):8s}"
        c = e.get("counts") or {}
        if c: line += " " + ", ".join(f"{a}={b}" for a, b in c.items())
        print(line)
        if f.get("rows"):
            print(f"      failed.tsv {f['rows']} rows (mtime {f['mtime']}):")
            for why, n in f["top"]:
                print(f"        {n:5d}  {why}")
    if eng:
        print(f"  engine: {eng.get('engine_version')} settings={eng.get('settings')} "
              f"unidock_tools={eng.get('unidock_tools')} gpu={eng.get('gpu_model')} "
              f"units_with_prov={v.get('n_units_with_prov')}")
