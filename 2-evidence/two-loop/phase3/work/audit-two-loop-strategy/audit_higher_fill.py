"""Assemble the rational tenth observation and its fill from cached exact roots.
audit_higher_contacts.py can regenerate the 90 contact numerators. The inner
exchange terms, raised return and oriented wall have independent archive inputs.
"""
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
from audit_evidence import A, AUDIT, P, angular, eliminate, minimal, mod, read

def run():
    snapshot = read(AUDIT/"audit-higher-roots.json")
    roots = snapshot["roots"]
    assert len(roots) == 90
    total = list(map(Q,read(A/"A0011-low-mhv.json")["low_first_velocity_MHV"]))+[Q(0)]*8
    blocks = []
    for mark in (4,5,6):
        raw = read(A/f"A0011-higher-3321-k1-B0-mark{mark}.json")
        sums = defaultdict(lambda:[Q(0)]*10)
        for key,v in raw["values"].items():
            angle,spec = map(int,key.split("/"))
            assert spec != mark
            contact = list(map(Q,roots[f"{mark}/{key}"]))
            assert list(map(mod,contact)) == v["contact"]
            summand = contact+[sum(map(Q,v["inner"]))]
            sums[angle] = list(map(sum,zip(sums[angle],summand,strict=True)))
        assert len(sums) == 5 and all(x == 0 for x in angular(sums,4,False))
        response = angular(sums,2 if mark == 6 else 1,False)
        assert list(map(mod,response)) == raw["projected"]
        blocks.append(list(map(str,response)))
        total = list(map(sum,zip(total,response,strict=True)))
    wall = Q(read(A/"A0011-wall-audit.json")["total"])
    assert wall == 4096
    row = total[:8] + [total[8]+total[9]+wall]
    old,v = minimal()
    updated = old+[row]
    residual = row[8]-sum(x*y for x,y in zip(row[:8],v,strict=True))
    shift = residual/row[0]
    fill = [v[0]+shift,*v[1:]]
    assert all(r[8] == sum(x*y for x,y in zip(r[:8],fill,strict=True)) for r in updated)
    assert len(eliminate(updated)[1]) == len(eliminate([r[:8] for r in updated])[1]) == 5
    field = list(map(mod,row))
    assert field == read(A/"A0011-ten.json")["full_first_higher"]
    data = [old[i] for i in (0,1,2,4)]+[row]
    det = eliminate([[r[j] for j in (1,2,3,4,0)] for r in data])[2]
    assert mod(det) == 28900 and mod(residual) == 15409 and mod(shift) == 12830
    return {"roots_over_Q":90,"quartic_angular_remainders_zero_Q":3,
            "unraised_by_mark":blocks,"wall":str(wall),"full_row_Q":list(map(str,row)),
            "sextic_fifth_minor_Q":str(det),"residual_Q":str(residual),"shift_Q":str(shift),
            "v_double_star_Q":list(map(str,fill)), "ten_equations_checked_Q":10,
            "ten_read_lower_augmented_ranks_Q":[5,5]}

if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
