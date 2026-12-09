#!/usr/bin/env python3
# check_job_outputs.py <output_dir> [<dir name under events/>]
import sys, os, glob, re
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError

d = sys.argv[1]
sub = sys.argv[2] if len(sys.argv) > 2 else "G4_CV"
files = sorted(glob.glob(os.path.join(d, "*.root")))
rows, bad = [], []
for path in files:
    f = ROOT.TFile.Open(path)
    if not f or f.IsZombie():
        bad.append((path, "cannot open")); continue
    h = f.Get(f"events/{sub}/POT")
    t = f.Get(f"events/{sub}/selected_exposure")
    if not h or not t:
        bad.append((path, "missing POT or selected_exposure")); f.Close(); continue
    rows.append((os.path.basename(path), h.Integral(), t.GetEntries()))
    f.Close()

if rows:
    spills = sorted(r[2] for r in rows)
    med = spills[len(spills) // 2]
    print(f"{len(files)} files, {len(rows)} readable, median spills/job {med}")
    print(f"total POT {sum(r[1] for r in rows):.6e}, total spills {sum(r[2] for r in rows)}\n")
    print("jobs with < 90% of the median spills:")
    for name, pot, n in rows:
        if n < 0.9 * med:
            print(f"  {name:60s} POT {pot:.3e}  spills {n}  ({n - med:+d} vs median)")
for path, why in bad:
    print(f"  BAD {os.path.basename(path)}: {why}")

# gaps in job numbering (assumes a number in the file name, e.g. _123.root)
idx = sorted(int(m.group(1)) for r in rows if (m := re.search(r"(\d+)\.root$", r[0])))
if idx:
    missing = sorted(set(range(idx[0], idx[-1] + 1)) - set(idx))
    print(f"\njob indices {idx[0]}..{idx[-1]}, missing: {missing if missing else 'none'}")