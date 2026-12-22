"""Independent signed replay for one second-family word and a constant-form input."""
import json
import numpy as np
import absolute_boundary as ab
import literal_boundary as literal
def main():
    _,h,a,_,_=ab.load()
    data=json.loads((ab.HERE/("extended-"+str(ab.P)+".json")).read_text())
    en=data["entries"][0];controls=[]
    for row in [0,131]:
        orient,full=literal.trace(h,a[row],en["word"])
        assert full==en["column"][row]
        controls.append(dict(type="literal second family",row=row,orientations=orient,signed=full))
    r=np.random.default_rng(320091)
    # The constant two-form u wedge a carries zero momentum. The remaining eight
    # momenta conserve. Feeding the zero two-form instead is a vanishing control.
    for t in range(8):
        k=r.integers(-2,3,(9,5));k[0]=0;k[8]=-k[:8].sum(axis=0)
        u=k.copy();u[0]=r.integers(-2,3,5);aa=r.integers(-2,3,(9,5))
        value=literal.nine(k,aa,literal.word,u)
        if value:
            zero=literal.nine(k,aa,literal.word)
            assert zero==0
            controls.append(dict(type="constant two-form",momentum=k.tolist(),form_covector=u[0].tolist(),potential=aa.tolist(),value=value,zero=zero))
            break
    print([(e["type"],e.get("signed",e.get("value"))) for e in controls])
    (ab.HERE/("controls-"+str(ab.P)+".json")).write_text(json.dumps(controls,indent=2)+"\n",encoding="ascii")
if __name__=="__main__":main()
