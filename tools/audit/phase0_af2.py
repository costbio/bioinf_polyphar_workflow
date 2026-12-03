import sys, pathlib
ROOT = pathlib.Path(sys.argv[1])
for r in ["Liver_cancer/net1", "Liver_cancer/net2", "Liver_cancer/net3"]:
    S = ROOT / r / "02_structures"
    acc = set()
    for ln in (S / "failed.tsv").read_text().splitlines()[1:]:
        if "alphafold.ebi.ac.uk" in ln:
            acc.add(ln.split("\t")[0].split("/")[0])
    gone, thin = [], []
    for a in sorted(acc):
        pdbs = [p for p in (S / a).glob("*.pdb")] if (S / a).is_dir() else []
        n = len([p for p in pdbs if not p.name.startswith("AF-")])
        if n == 0:
            gone.append(a)
        elif n <= 2:
            thin.append(f"{a}({n})")
    print(f"\n{r}: {len(acc)} accessions lost their AlphaFold model")
    print(f"   dropped out of the study entirely (no PDB chain either): "
          f"{len(gone)}  {', '.join(gone) if gone else ''}")
    print(f"   left with 1-2 PDB chains only: {len(thin)}  {', '.join(thin)}")
