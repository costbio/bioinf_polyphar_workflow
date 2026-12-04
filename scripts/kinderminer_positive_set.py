#!/usr/bin/env python3
"""Turn KinderMiner disease-drug results into positive-set rows for `polyphar stats`.

WHY THIS EXISTS
---------------
The manuscript's enrichment analysis ("Enrichment of disease-associated molecules through
the workflow", Figures 6D-L) stratifies the surviving candidates into TWO disease-relevant
groups, not one:

    "FDA-approved"            a DrugBank indication for the disease
    "KinderMiner significant" a literature-inferred disease association, p < 0.05

`inputs/positive_sets.csv` carries only the first. This script writes the second, so the
tier grid reports both -- it was the KinderMiner group that carried most of the 2023
numbers (39 molecules for HCC subtype 2, against 3 FDA-approved drugs).

WHY THE 2023 FILES ARE STILL VALID AGAINST v2 TARGETS
-----------------------------------------------------
KinderMiner scores a DRUG against a DISEASE: `A_term` is the disease, `B_term` is the drug.
The result does not depend on which proteins we selected, so re-selecting targets does not
invalidate it. What IS invalidated is SerialKinderMiner (`serialkinderminer_*.tsv`, whose
`B_term` is a GENE): it is keyed on the 2023 target list, and per the Methods its input is
the subset of drugs passing the Fisher-significant grid cells, so it sits downstream of the
grid as well. Rerun that one; reuse this one.

The only cost of reuse is staleness: these files were counted against a PubMed snapshot of
~39.46M abstracts. The snapshot size is carried into the `source` column of every row it
writes, so the Methods can state it.

USAGE
-----
    python3 scripts/kinderminer_positive_set.py \
        --km km_hcc=/path/to/kinderminer-3363-results.tsv \
        --km km_ad=/path/to/kinderminer-3364-results.tsv \
        --append inputs/positive_sets.csv

`--append` keeps the existing guideline rows and adds the KinderMiner ones; it refuses to
run twice over the same set name unless `--replace` is given, so a repeated invocation
cannot silently double a set. Use `-o` instead to write a standalone file.

Drug names are passed through VERBATIM and the `ID` column is left empty, so matching is
`read_positive_sets`' own case-insensitive name lookup against the dockable library. A name
that matches no library record, or several (the 35 `Molecule-1` records), is NOT silently
dropped: it comes back through the stats stage's unresolved list into `failed.tsv` and
`summary.md`, which is where a count the Methods has to state belongs.
"""

import argparse
import csv
import sys
from pathlib import Path

A_TERM, B_TERM, P_VALUE = "A_term", "B_term", "p value"
COLUMNS = ["set", "ID", "name", "subgroup", "source"]


def read_kinderminer(path: Path, alpha: float) -> tuple:
    """([(drug name, p, disease)] with p < alpha, total rows, [disease terms seen]).

    Keeps the smallest p per drug name: KinderMiner emits one row per pair, but a file
    assembled from several runs can repeat a drug, and silently keeping whichever row came
    last would make the set depend on row order."""
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise ValueError(f"{path}: no rows")
    missing = [c for c in (A_TERM, B_TERM, P_VALUE) if c not in rows[0]]
    if missing:
        raise ValueError(
            f"{path}: missing column(s) {', '.join(missing)}. This script wants a "
            f"KinderMiner disease-drug file (A_term = disease, B_term = drug). A "
            f"SerialKinderMiner file has B_term = gene and C_term = drug instead, and is "
            f"target-specific -- it cannot be reused across a target change.")
    if B_TERM in rows[0] and "C_term" in rows[0]:
        raise ValueError(f"{path}: has a C_term column, so this is a SerialKinderMiner "
                         f"file. It is keyed on the target list and must be rerun, not "
                         f"converted.")
    best: dict = {}
    diseases = []
    for r in rows:
        disease = (r.get(A_TERM) or "").strip()
        if disease and disease not in diseases:
            diseases.append(disease)
        name = (r.get(B_TERM) or "").strip()
        raw = (r.get(P_VALUE) or "").strip()
        if not name or not raw:
            continue
        try:
            p = float(raw)
        except ValueError:
            continue
        if p >= alpha:
            continue
        key = name.lower()
        if key not in best or p < best[key][1]:
            best[key] = (name, p, disease)
    return sorted(best.values(), key=lambda t: (t[1], t[0].lower())), len(rows), diseases


def source_text(path: Path, disease: str, p: float, total: int) -> str:
    return (f"KinderMiner p={p:.3g} for {disease!r}; literature-inferred disease "
            f"association, not a guideline indication; {path.name}, {total} drugs scored")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--km", action="append", default=[], metavar="SET=PATH", required=True,
                    help="a set name and the KinderMiner TSV to build it from, e.g. "
                         "km_hcc=kinderminer-3363-results.tsv. Repeatable.")
    ap.add_argument("--alpha", type=float, default=0.05,
                    help="significance cutoff on the KinderMiner p value (default 0.05, "
                         "the manuscript's)")
    out = ap.add_mutually_exclusive_group(required=True)
    out.add_argument("-o", "--output", type=Path, help="write a standalone positive-set CSV")
    out.add_argument("--append", type=Path, metavar="CSV",
                     help="add these rows to an existing positive-set CSV, keeping it")
    ap.add_argument("--replace", action="store_true",
                    help="with --append, drop any rows already carrying these set names "
                         "instead of refusing")
    args = ap.parse_args(argv)

    if not 0 < args.alpha <= 1:
        ap.error(f"--alpha must be in (0, 1], got {args.alpha}")

    specs = []
    for item in args.km:
        if "=" not in item:
            ap.error(f"--km wants SET=PATH, got {item!r}")
        name, _, raw = item.partition("=")
        name = name.strip().lower()
        if not name or not raw.strip():
            ap.error(f"--km wants SET=PATH, got {item!r}")
        specs.append((name, Path(raw.strip())))
    dupes = sorted({n for n, _ in specs if [m for m, _ in specs].count(n) > 1})
    if dupes:
        ap.error(f"--km names a set more than once: {', '.join(dupes)}")

    new_rows = []
    for name, path in specs:
        if not path.is_file():
            print(f"error: {path} not found", file=sys.stderr)
            return 1
        hits, total, diseases = read_kinderminer(path, args.alpha)
        if not hits:
            print(f"error: {path}: no drug reached p < {args.alpha:g}; an empty positive "
                  f"set is a missing input, not a result", file=sys.stderr)
            return 1
        if len(diseases) > 1:
            print(f"warning: {path} mixes {len(diseases)} disease terms "
                  f"({', '.join(diseases)}); every row is going into the single set "
                  f"{name!r}", file=sys.stderr)
        for drug, p, disease in hits:
            new_rows.append({"set": name, "ID": "", "name": drug, "subgroup": "",
                             "source": source_text(path, disease, p, total)})
        print(f"{name}: {len(hits)} drugs at p < {args.alpha:g} "
              f"(of {total} scored) from {path.name}")

    names = {n for n, _ in specs}
    kept = []
    target = args.append or args.output
    if args.append:
        if not args.append.is_file():
            print(f"error: {args.append} not found; use -o to write a new file",
                  file=sys.stderr)
            return 1
        with open(args.append, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh)
            header = reader.fieldnames or []
            existing = list(reader)
        if "set" not in header:
            print(f"error: {args.append} has no `set` column; it is not a positive-set "
                  f"CSV", file=sys.stderr)
            return 1
        clash = sorted({(r.get("set") or "").strip().lower() for r in existing} & names)
        if clash and not args.replace:
            print(f"error: {args.append} already has rows for {', '.join(clash)}. "
                  f"Appending would double the set. Re-run with --replace to rebuild "
                  f"them, or drop those rows by hand.", file=sys.stderr)
            return 1
        kept = [r for r in existing
                if (r.get("set") or "").strip().lower() not in names]
        if clash:
            print(f"--replace: dropped {len(existing) - len(kept)} existing row(s) for "
                  f"{', '.join(clash)}")

    fields = COLUMNS[:]
    for r in kept:                       # never lose a column the file already carried
        for k in r:
            if k and k not in fields:
                fields.append(k)
    with open(target, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in kept + new_rows:
            w.writerow({k: r.get(k, "") for k in fields})
    print(f"wrote {len(kept) + len(new_rows)} rows to {target} "
          f"({len(kept)} kept, {len(new_rows)} new)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
