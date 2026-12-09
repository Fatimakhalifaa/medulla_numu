#!/usr/bin/env python3
"""add_lepton_p_ana.py <file.root> [<file.root> ...]
Adds reco_lepton_p_ana [MeV/c] to every events/*/selected tree:
  contained leading muon -> reco_leading_muon_p ; exiting -> 1000 * true_muon_momentum_synth.
Exiting events without a valid proxy (data, offbeam, no true match) keep reco_leading_muon_p (MCS)
and get reco_lepton_p_from_proxy = 0."""
import sys
import math
import array
import ROOT

#NEW, FLAG = "reco_lepton_p_ana", "reco_lepton_p_from_proxy"
NEW, FLAG = "reco_leading_muon_p_ana", "reco_leading_muon_p_from_proxy"
CONT, P_RECO, P_PROXY = "reco_leading_muon_containment", "reco_leading_muon_p", "true_muon_momentum_synth"

for path in sys.argv[1:]:
    f = ROOT.TFile.Open(path, "UPDATE")
    for dkey in f.Get("events").GetListOfKeys():
        t = f.Get(f"events/{dkey.GetName()}/selected")
        if not t or not isinstance(t, ROOT.TTree):
            continue
        names = {b.GetName() for b in t.GetListOfBranches()}
        if NEW in names:
            print(f"{path}:{dkey.GetName()}  already has {NEW}, skipped"); continue
        if not {CONT, P_RECO} <= names:
            print(f"{path}:{dkey.GetName()}  missing {CONT}/{P_RECO}, skipped"); continue
        has_proxy = P_PROXY in names
        v, fl = array.array("d", [0.0]), array.array("d", [0.0])
        b1 = t.Branch(NEW, v, f"{NEW}/D")
        b2 = t.Branch(FLAG, fl, f"{FLAG}/D")
        n_proxy = 0
        for i in range(t.GetEntries()):
            t.GetEntry(i)
            p = getattr(t, P_RECO)
            fl[0] = 0
            if getattr(t, CONT) != 1 and has_proxy:
                q = getattr(t, P_PROXY)
                if math.isfinite(q) and q > 0:
                    p, fl[0] = 1000.0 * q, 1
            v[0] = p
            n_proxy += fl[0]
            b1.Fill(); b2.Fill()
        f.cd(f"events/{dkey.GetName()}")
        t.Write("", ROOT.TObject.kOverwrite)
        # keep Run, Subrun, Evt as the LAST three branches (run_systematics assumes this)
        for arr in (t.GetListOfBranches(), t.GetListOfLeaves()):
            objs = [arr.At(i) for i in range(arr.GetEntriesFast())]
            ids = [o for o in objs if o.GetName() in ("Run", "Subrun", "Evt")]
            rest = [o for o in objs if o.GetName() not in ("Run", "Subrun", "Evt")]
            for i in range(arr.GetEntriesFast()):
                arr.RemoveAt(i)              # detach only, does not delete the objects
            arr.Compress()
            for o in rest + sorted(ids, key=lambda o: ("Run", "Subrun", "Evt").index(o.GetName())):
                arr.Add(o)
        print(f"{path}:{dkey.GetName()}  {t.GetEntries()} entries, {n_proxy} with proxy momentum")
    f.Close()