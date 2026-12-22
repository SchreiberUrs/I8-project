"""Run A22's unchanged exact single-axis flow automaton and retain flags for the measured path words."""
import argparse
from collections import Counter
import os
import subprocess
from B21_common import WORK,TRACK,AW,controls,record,timing,perf_counter,json
from B19_scratch import scratch
from B21_mixed import CSC


def main(verify):
    controls();tic=perf_counter()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21Orbit.exe';a=t/'subrows.txt'
        subprocess.run([CSC,'/nologo','/optimize+','/main:B21Orbit','/out:'+str(exe),WORK/'B21Orbit.cs',AW/'A0022Flow.cs'],env=env,cwd=TRACK,check=True)
        subprocess.run([exe,a],env=env,cwd=TRACK,check=True)
        r=[list(map(int,z.split())) for z in a.read_bytes().splitlines()]
    d2=[v[1] for v in r if v[0]==2 and v[-1]];d3=[v[1:4] for v in r if v[0]==3 and v[-1]]
    tab=json.loads((WORK/'B21-two-switch-integral.json').read_bytes())
    nz=[v['spinor7_boson_mask'] for v in tab['individual_allocations'] if v['signed_one_orientation_over_pi']!='0']
    assert set(nz)<=set(d2)
    end=[v[1] for v in r if v[0]==4 and v[-1]]
    record('endpoint-inventory',dict(H_C_RS_cubic_pair_masks=end,H_C_RS_cubic_pair_orbits=len(end),
           counting='Two differently labelled external gravitini distinguish the two decorated cubic endpoints. The three distinct free H, C and RS paths are quotiented by the 3! path permutations. Both ends are marked, so there is no unmarked short-bubble grouping deduction.'),verify)
    ev=[v[1:3] for v in r if v[0]==6 and v[-1]]
    one=[v[1] for v in r if v[0]==7]
    three=[v[1:4] for v in r if v[0]==8 and v[-1]]
    record('even-mark-inventory',dict(single_full_form_contact=one[0],two_marks_even=ev,
           three_form_marks=three,three_even_form_count=len(three),
           definition='The two even form-line marks carry the two external spinors together on one. The middle path species is H or C, coded 0 and 1. For the three pure-C line marks, the two-spinor mark is at the first endpoint (role 0, raw pure marks ordered) or the middle (role 1, pure masks in strictly increasing numerical order). The ordered native path and its reversed word agree for each retained case.'),verify)
    fp=[v[1] for v in r if v[0]==5 and v[-1]]
    record('fp-endpoint-inventory',dict(directed_C_susy_ghost_pair_masks=fp,directed_C_susy_ghost_pair_orbits=len(fp),
           counting='Two SUSY ghosts make one directed cycle with a single real form path. Both external spinors occur at the same endpoint through a metric current. Endpoint interchange distinguishes which set carries them; the two raw endpoint orders make one A22 directed orbit. Null transfers can remain in this inventory.'),verify)
    stats=Counter((v.bit_count(),s) for v,m,s in d3)
    out=dict(complete_A22_compiled_spotcheck=[1369715540,435839835,7476831],two_switch_masks=d2,
             two_switch_orbits=len(d2),three_switch_rows=d3,three_switch_pattern_counts=[[n,s,x] for (n,s),x in sorted(stats.items())],
             three_mark_orbits=len(d3),three_mark_raw=len([v for v in r if v[0]==3]),
             convention='One A22 reversal orbit per retained row. All rows fix the distinct physical spinor 7 before 8, with three unlabelled-path choices restored in the graph amplitude. Third-mark classes 0 and 1 place a C-C mark outside the switches, class 2 an RS-RS mark between them. Compiled charge ceiling is the exact marginal one-axis automaton used for the limiting hard-H row; additional spectator-axis zeros can occur at the supplied physical waves.')
    print(record('subrow-inventory',out,verify),len(d2),len(d3),flush=True)
    timing('subrow-inventory',dict(wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--verify',action='store_true');main(cli.parse_args().verify)
