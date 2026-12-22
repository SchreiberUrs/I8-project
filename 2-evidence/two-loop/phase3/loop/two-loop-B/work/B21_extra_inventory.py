"""Bound the exact grouped subrow through three marks by a second enumeration of all nine-label cuts."""
import argparse
from collections import Counter
import os
import subprocess
from B21_common import WORK,TRACK,AW,controls,record,timing,perf_counter,json
from B19_scratch import scratch
from B21_mixed import CSC

def main(verify):
    tic=perf_counter();controls()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21Orbit.exe';out=t/'subrows.txt'
        subprocess.run([CSC,'/nologo','/optimize+','/main:B21Orbit','/out:'+str(exe),WORK/'B21Orbit.cs',AW/'A0022Flow.cs'],env=env,cwd=TRACK,check=True)
        subprocess.run([exe,out],env=env,cwd=TRACK,check=True)
        raw=[list(map(int,s.split())) for s in out.read_bytes().splitlines()]
    coupled=[r[1:-1] for r in raw if r[0]==9 and r[-1]]
    needed=[r[1:-1] for r in raw if r[0]==10 and r[-1]]
    bounded=next(r[1:] for r in raw if r[0]==11)
    form=json.loads((WORK/'B21-even-mark-inventory.json').read_bytes())
    old=json.loads((WORK/'B21-subrow-inventory.json').read_bytes())
    assert bounded[0]==form['single_full_form_contact'] and bounded[1]==old['two_switch_orbits']+len(form['two_marks_even'])
    assert bounded[2]==len(needed)+len(coupled)+len(form['three_form_marks'])+old['three_mark_orbits']
    counts=Counter((role,f,g) for m,u,role,f,g in coupled)
    res=dict(all_one_two_three_mark_grouped_A22_counts=bounded,two_even_flips=coupled,
        by_paired_role_and_inner_species=[[r,f,g,n] for (r,f,g),n in sorted(counts.items())],
        one_pure_metric_form_transition_two_single_fermion_switches=needed,
        missing_pair_middle_HH=sum(role==1 and f==g==0 for m,u,role,f,g in coupled),
        odd_metric_gravitino_switch_count=len(needed),remaining_four_or_more_marks=7476831-sum(bounded),
        definition='A second enumeration visits all ordered nine-label partitions into one, two or three nonempty blocks, propagates each of the three physical species with the unchanged A22 automaton, and applies reversal including the one-mark fixed terms. These counts equal the disjoint parity- and species-resolved inventories. Field codes 0 and 1 mean metric and three-form.')
    print(record('coupled-mark-inventory',res,verify),bounded,len(coupled),len(needed),flush=True)
    timing('coupled-mark-inventory',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

