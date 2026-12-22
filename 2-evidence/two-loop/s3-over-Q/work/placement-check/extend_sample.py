# Retain the random empty unit; sample replacements before inspecting any unit sums.
from sample import *
manifest=json.loads((ROOT/"sample.json").read_text())
files=sorted((ROOT.parent/"s3-run-p2"/"results"/"units").glob("s3_*_*_*.npz"))
rng=random.Random(82913062)
used=rng.sample(files,3)
while sum(bool(u["places"]) for u in manifest["units"])<3:
    f=rng.choice([p for p in files if p not in used]);used.append(f)
    unit=tuple(map(int,f.stem.split("_")[1:]))
    places=list(i8theta.placements(*unit))
    manifest["units"].append(dict(file=f.name,unit=unit,places=places))
(ROOT/"sample.json").write_text(json.dumps(manifest,separators=(",",":"))+"\n")
print([(u["file"],len(u["places"])) for u in manifest["units"]])

