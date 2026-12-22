"""Evaluate the actual lifted hook at each high exterior mask and on a full degree-ten row sector."""
from B11_hook_exact import Hook,W,digest
from B11_fibre import masks_for,weight,mod
import json
def main():
    H=Hook()
    groups=[(4,4,0,0),(5,5,1,1),(6,6,0,0),(3,3,1,1),(4,4,2,2)]
    want=(2,0,-2);out={}
    for ix,occ in enumerate(groups):
        # K and J* weights add on a Fourier coefficient, so all other high
        # components of this zero-charge pure hook vanish identically.
        ms=[m for m in masks_for(occ) if (sum(weight(m))==0 if ix<3 else weight(m)==want)]
        vals={str(m):str(v) for m in ms if (v:=H.value(m))}
        out[str(occ)]=dict(eligible=len(ms),nonzero=len(vals),values=vals)
        print(occ,len(ms),len(vals),flush=True)
    path=W/'B11-hook-components.json'
    paths=[W/f for f in ('B11_hook_components.py','B11_hook_exact.py','B11_fibre.py','B11_rotation.py','B11-hook-kinematic-89801-0.json')]
    path.write_text(json.dumps(dict(exact_components=out,weight=list(want),inputs={p.name:digest(p) for p in paths}),separators=(',',':'))+'\n',encoding='utf-8')
    print(digest(path),flush=True)
if __name__=='__main__':main()

