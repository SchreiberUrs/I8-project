"""Replay the tensor certificates. All temporary data live under the supplied scratch parent."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from uuid import uuid4
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
DIAG = "certificates/order3-diagnostics/"
TRANSFER = DIAG + "ordinary-transfer/"
H6 = "certificates/order3-H6/"
NINE = "certificates/nine-leg-reference/"
SEP = "certificates/order3-centered-separation/order3-centered-separation.zip"

def unpack(archive, destination, names):
    for name in sorted(names):
        target = (destination / name).resolve()
        if not target.is_relative_to(destination) or target == destination:
            raise ValueError(name)
        target.parent.mkdir(parents=True, exist_ok=True)
        with archive.open(name) as source, target.open("wb") as out:
            shutil.copyfileobj(source, out)

def invoke(root, script):
    path = root / script
    print("Running", script, flush=True)
    subprocess.run([sys.executable, "-B", str(path)], cwd=path.parent, check=True)

def verify_hashes(archive):
    for line in archive.read("SHA256SUMS").decode().splitlines():
        digest, name = line.split("  ", 1)
        with archive.open(name) as source:
            if hashlib.file_digest(source, "sha256").hexdigest() != digest:
                raise ValueError("Checksum mismatch in " + name)

def run(root, mode):
    with ZipFile(HERE / "audits.zip") as archive:
        verify_hashes(archive)
    with ZipFile(HERE / "certificates.zip") as archive:
        verify_hashes(archive)
        if mode == "hash":
            return
        names = set(archive.namelist())
        if mode == "core":
            needed = {SEP, DIAG+"D2-audit.zip", TRANSFER+"d9-mixed-result.json",
                      H6+"anatomy.json", NINE+"current.json",
                      "certificates/20261116T141606Z-seven-current.zip"}
            needed.update(n for n in names if n.startswith(("classification/","superspace-order3/","order3-paper/")))
            needed.update("order3-onshell/"+n for n in ["soft_root.py","soft-root.json","check_separation.py"])
        elif mode == "graphs":
            needed = {TRANSFER+"D9-ordinary-ten-wave.zip", "order3-onshell/marked-parent-graph-rows.json.gz"}
        elif mode == "lower":
            needed = {"certificates/20261116T141606Z-seven-current.zip"}
        elif mode == "cold":
            needed = {TRANSFER+"D9-ordinary-ten-wave.zip"}
        elif mode == "physical":
            needed = {DIAG+"D5-audit.zip", TRANSFER+"D8-ordinary-soft.zip", TRANSFER+"D9-ordinary-ten-wave.zip"}
        else:
            needed = {n for n in names if n.startswith((H6,NINE,"audit-order3/","order3-onshell/"))}
            needed.update({SEP, DIAG+"D2-audit.zip", DIAG+"D4-audit.zip", TRANSFER+"d9-mixed-result.json",
                           "order2/replays/order3-separation-independent.zip"})
        unpack(archive, root, needed)
    if mode in ("marked-sample","marked-native"):
        import gzip
        with ZipFile(HERE/"marked-native.zip") as z:
            # It is a small source-only packet of the frame builder and its import closure.
            unpack(z,root,z.namelist())
        folder=root/"order3-onshell"
        project=root/"project"
        def regenerate(script,*args):
            subprocess.run([sys.executable,"-B",str(folder/script),str(project),*args],cwd=folder,check=True)
        if mode == "marked-sample":
            regenerate("marked_parents.py","--end","1","--jobs","1")
            with gzip.open(folder/"marked-parents.json.gz","rt") as g:
                expected = json.load(g)["rows"][0]
            got = [[int(x) for x in line.split()] for line in (folder/"parent-work/r-000-72.txt").read_text().splitlines()]
            assert got == expected
        else:
            outputs=["marked-parents.json.gz","marked-extra.json.gz","654-outside-chart.json.gz"]
            def read_table(n):
                with gzip.open(folder/n,"rt") as g:
                    return json.load(g)
            for n,script in zip(outputs,("marked_parents.py","marked_extra.py","verify_654_all.py")):
                expected=read_table(n)
                # This file belongs to the unique temporary replay directory.
                (folder/n).unlink()
                regenerate(script)
                assert read_table(n)==expected
    elif mode == "graphs":
        import gzip
        import numpy as np
        from graph_rows import check_table
        with ZipFile(root/(TRANSFER+"D9-ordinary-ten-wave.zip")) as z:
            with z.open("d9-local-graphs.txt") as source:
                graphs = np.loadtxt(source, dtype=int)
        with ZipFile(HERE/"marked-native.zip") as z:
            parents = json.loads(z.read("audit-order3/upper-test/parents.json"))
        with gzip.open(root/"order3-onshell/marked-parent-graph-rows.json.gz", "rt") as source:
            check_table(graphs, parents, json.load(source))
    elif mode == "core":
        invoke(HERE,"early_layer.py")
        for script in ["classification/verify.py","superspace-order3/verify_axion.py","order3-onshell/check_separation.py"]:
            invoke(root,script)
        # Compare the regenerated control polynomials and soft fixtures, not just their totals.
        sys.path[:0] = [str(root/"order3-paper"),str(root/"order3-onshell")]
        sys.dont_write_bytecode = True
        from plane_control import control
        from soft_root import receipt
        assert json.loads(json.dumps(control())) == json.loads((root/"order3-paper/plane-control.json").read_bytes())
        assert json.loads(json.dumps([receipt(n) for n in (5,7,9)])) == json.loads((root/"order3-onshell/soft-root.json").read_bytes())
    elif mode == "physical":
        for directory, packet, script in [("seven",DIAG+"D5-audit.zip","d5_verify.py"),
                ("gauge",TRANSFER+"D8-ordinary-soft.zip","verify_d8.py"),
                ("ten",TRANSFER+"D9-ordinary-ten-wave.zip","verify_d9.py")]:
            with ZipFile(root/packet) as z:
                if directory=="seven":
                    names=[n for n in z.namelist() if n.endswith((".json",".npz"))]
                elif directory=="gauge":
                    names=["d8-soft-read.json","d8-ordinary-cut-input.json"]
                else:
                    names=["d9-"+n for n in ["ordinary-cut-coverage.json","seven-evaluation-map.json.gz",
                        "mixed-result.json","response-result.json","response-values.txt","upper-result.json",
                        "upper-attachments.bin","classical-spin.json","ordinary-cubic-frames.bin","fixed-inputs.json.gz"]]
                    names.extend("d9-"+n+"-"+str(b)+".txt" for b in (5,7) for n in ("physical-coefficients","daughter-values"))
                unpack(z,root/directory,[script,*names])
            invoke(root,directory+"/"+script)
    elif mode == "lower":
        with ZipFile(HERE/"classical.zip") as z:
            unpack(z,root/"classical", ["check_classical_euler_projection.py","check_dimension_zero_conventional_map.py",
                "check_q_unrestricted.py","q-unrestricted.json"])
        record = root/"classical/q-unrestricted.json"
        expected = json.loads(record.read_bytes())
        invoke(root,"classical/check_q_unrestricted.py")
        assert json.loads(record.read_bytes()) == expected
        invoke(root,"classical/check_classical_euler_projection.py")
        packet = root/"certificates/20261116T141606Z-seven-current.zip"
        with ZipFile(packet) as z:
            unpack(z,root/"seven",["work/second-night/dimensions.py","night_volume_schur.py"])
        sys.path.insert(0,str(root/"seven/work/second-night"))
        sys.dont_write_bytecode = True
        from dimensions import sector
        for b,expected in zip((1,3,5,7),(67,585,497,31)):
            terms,total = sector(7,b,29)
            assert total == expected
            print("Seven-leg conservation terms", b, terms, total, flush=True)
    elif mode == "cold":
        # Regenerate the word contractions from integer frames; no research checkout is needed.
        with ZipFile(root/(TRANSFER+"D9-ordinary-ten-wave.zip")) as z:
            needed = {"rebuild_d9.py","D9Eval.cs","D9Upper.cs"}
            needed.update("d9-"+n for n in ["seven-evaluation-map.json.gz","full-trial-words.bin",
                "response-example.bin","response-unit.txt","response-values.txt","upper-attachments.bin",
                "local-graphs.txt","ordinary-cubic-frames.bin"])
            for b in (5,7):
                needed.update({f"d9-physical-words-{b}.bin",f"d9-physical-coefficients-{b}.txt",
                               f"d9-daughter-values-{b}.txt"})
            unpack(z,root/"native",needed)
        invoke(root,"native/rebuild_d9.py")
    elif mode == "kernel":
        # A historical Python parity expression with a negative exponent would
        # return a float. Preserve the archived bytes and use integer parity in scratch.
        script = root/H6/"global_bound.py"
        source = script.read_text(encoding="utf-8-sig")
        old = '    exec(compile(data,name,"exec"),module)'
        new = ('    if name == "d4_full_matrix.py":\n'
               '        assert data.count(b"(-1)**(l+p+1)") == 1\n'
               '        data = data.replace(b"(-1)**(l+p+1)", b"(1 if (l+p+1)%2==0 else -1)")\n'
               '    exec(compile(data,name,"exec"),module)')
        assert old in source
        # The verifier separately authenticates the original producer.
        source = source.replace("    module = {", "    original_hash = hashlib.sha256(data).hexdigest()\n    module = {")
        source = source.replace("return module, hashlib.sha256(data).hexdigest()", "return module, original_hash")
        script.write_text(source.replace(old,new),encoding="utf-8")
        for n in ("anatomy","global_bound","marked_bound","plane_zero","saturation"):
            invoke(root,H6+n+".py")
    elif mode == "marked":
        for n in ("rooted_character","shear_ranks","marked_chart","marked_image","bare_source","literal_654","verify_654_all"):
            invoke(root,"order3-onshell/"+n+".py")
        receipt = json.loads((root/"order3-onshell/rooted-shear.json").read_bytes())
        assert receipt["outgoing"] == 28 and receipt["upper"] == 3813
    print(mode, "passed", flush=True)

if __name__ == "__main__":
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Use normal Python with assertions enabled.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("hash","core","physical","kernel","marked","cold","lower","graphs","marked-sample","marked-native"), default="core", nargs="?")
    parser.add_argument("--scratch",type=Path,help="existing parent for disposable scratch")
    args=parser.parse_args()
    manifest = HERE/"SHA256SUMS"
    for row in manifest.read_text(encoding="utf-8-sig").splitlines():
        digest,name = row.split("  ",1)
        with (HERE/name).open("rb") as source:
            if hashlib.file_digest(source,"sha256").hexdigest() != digest:
                raise SystemExit("Release checksum mismatch in " + name)
    parent = (args.scratch or Path(tempfile.gettempdir())).resolve()
    tmp = parent / ("ward-" + uuid4().hex)
    tmp.mkdir(mode=0o755)
    try:
        run(tmp,args.mode)
    finally:
        if tmp.parent == parent:
            shutil.rmtree(tmp)
