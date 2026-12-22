#!/usr/bin/env python3
"""G4b audit: check that every Old string of oldnew.py occurs exactly once in the snapshot copy and in the live
paper-3 source, and that no New string is already present. Standard library only.
Usage: python3 -B check_oldnew.py <snapshot_src_dir> [<live_src_dir>]"""
import sys, os, hashlib, importlib.util
here=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location("oldnew", os.path.join(here,"oldnew.py"))
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
dirs=sys.argv[1:] or [os.path.join(here,"..","snapshot","paper3-src")]
ok=True
for d in dirs:
    print(f"== {d}")
    for e in m.OLDNEW:
        p=os.path.join(d,e["file"])
        txt=open(p,encoding="utf-8").read()
        n_old=txt.count(e["old"]); n_new=txt.count(e["new"]) if e["new"]!=e["old"] else -1
        sha=hashlib.sha256(open(p,"rb").read()).hexdigest()[:16]
        status="OK" if n_old==1 and n_new==0 else "CHECK"
        ok&= status=="OK"
        print(f"{e['id']:5s} {e['file']:20s} sha256[:16]={sha} old_count={n_old} new_already_present={n_new} {status}")
print("ALL OK" if ok else "SOME CHECKS FAILED")
