"""Authenticate the rank-six pilot and replay either its inexpensive checks or its full single-worker computation."""
import argparse
import ast
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from time import perf_counter
from B21_common import WORK,TRACK,AW,controls
from B21_extended_benchmark import checked

MANIFEST=WORK/'B21-manifest.json'
VERIFY=WORK/'B21-verification.json'
A22='73236b7c71de33aa480525edb1876863060b6e867fdc6a32529bbbe589f9fe9f'
B19='88e2b7c237e4be8efd9912437b092f9040080cb0021af7bbb187ea30c227837d'
SUPERSEDED={'B21-ghost-operators.json','B21-ghost-operators.bin.gz','B21-time-ghost-operators.json'}
def digest(path):
    h=sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()

def read(p):return json.loads(p.read_bytes())

def seal(path,v):
    b=(json.dumps(v,sort_keys=True,indent=2)+'\n').encode()
    if path.is_file():assert b==path.read_bytes(),path
    else:
        with path.open('xb') as f:f.write(b)

def inputs():
    am=AW/'A0022-manifest.json';assert digest(am)==A22
    assert digest(WORK/'B19-manifest.json')==B19
    pinned=read(am);assert len(pinned)==315
    out=set()
    for k,want in pinned.items():
        p=(AW.parent/k).resolve()
        assert digest(p)==want,(k,want)
    out.update([am,AW/'A0022-verification.json',AW.parent/'outbox/REPORT-A-0022.md',TRACK/'outbox/REPORT-B-0019.md',
                TRACK/'outbox/REPORT-B-0020.md',TRACK/'inbox/INSTR-B-0021.md',WORK/'B19-manifest.json',WORK/'B20-manifest.json',
                WORK/'B19-delivery-price.json',AW/'A0022Flow.cs'])
    for name in ('A0012-grouped-price','A0021-price-pooled','A0021-rank4-price','A0021-complete-price',
                 'A0022-rank-three-period','A0022-number-select'):
        out.add(AW/(name+'.json'))
    for p in WORK.glob('B21*'):
        if p.is_file() and p not in (MANIFEST,VERIFY) and p.name not in SUPERSEDED:out.add(p)
        elif p.is_dir():out.update(q for q in p.rglob('*') if q.is_file())
    out.update((TRACK/'outbox').glob('NOTE-B-0021-*.md'))
    # Follow Python imports into local A/B research sources independent of import order.
    queue=[p for p in out if p.suffix=='.py'];seen=set()
    while queue:
        p=queue.pop()
        if p in seen:continue
        seen.add(p);tree=ast.parse(p.read_text(encoding='utf-8-sig'))
        names=set()
        for n in ast.walk(tree):
            if isinstance(n,ast.Import):names.update(v.name.split('.')[0] for v in n.names)
            elif isinstance(n,ast.ImportFrom) and n.module:names.add(n.module.split('.')[0])
        for name in names:
            choices=[q for root in (WORK,AW) if (q:=root/(name+'.py')).is_file()]
            if choices:
                dep=choices[0];out.add(dep);queue.append(dep)
    return out

def inventory():
    return dict(sorted((os.path.relpath(p,TRACK).replace('\\','/'),digest(p)) for p in inputs()))

def scientific():
    def R(s):return read(WORK/('B21-'+s+'.json'))
    w=R('site');assert w['rank']==6 and w['proper_independent_masses']==246
    assert R('both-spin-trees')['complete_nine_label_proper_stationary_currents']==501
    assert R('susy-generator-check') and R('coupled-mark-inventory')['all_one_two_three_mark_grouped_A22_counts']==[1,311,12957]
    ph=R('physical-cubic-pair');fp=R('directed-fp-cubic-pair')
    assert (ph['A22_physical_ungrouped_orbits'],ph['active_integrals'])==(128,108)
    assert (fp['A22_directed_ungrouped_orbits'],fp['active_integrals'])==(48,42)
    grades=R('graded-inventory');density=R('coefficient-density')['blocks']
    assert grades['total_inventories']==[1369715540,435839835,7476831]
    assert density['physical_H_C_RS_cubic']['nonzero']==[27165206,37604092]
    u=R('complete-subrow-benchmark');price=R('measured-price')
    from B21_extension import receipt
    n=list(u['complete_physical_FP_grouped_orbits'])
    for stage in ('odd','central'):
        if receipt(stage).is_file():n[2]+=R('extension-'+stage)['grouped_orbits']
    assert n==price['matched_measured_event_inventories']
    assert n[2]+price['matched_grade_three_remainder']==13269
    assert price['conditional_hybrid_compiled_row_seconds']>price['original_separate_row_seconds']
    assert price['conditional_selected_project_total_if_all_other_prices_held']==4175403099448759.0
    summary=R('final-subrow')
    assert summary['matched_full_sews']==[192,48,13269] and summary['nonzero_full_sews']==[164,42,9675]
    zero=summary['site_zero_certificate'];assert [a+b+c for a,b,c in zip(summary['matched_full_sews'],zero['all_additional_exact_zeros_outside_full_sews'],zero['unresolved_contractions_by_class'])]==grades['total_inventories']
    assert summary['forecast']['selected_representative_worker_seconds']==min(summary['forecast']['updated_compiled_charging_validation'],summary['forecast']['updated_separate_charging_setup'])
    return summary

def quick():
    jobs=['B21_two_switch.py','B21_three_periods.py','B21_even_periods.py','B21_fp_periods.py','B21_outer.py --aggregate',
          'B21_center.py --aggregate','B21_cubic.py --aggregate','B21_three_form.py --aggregate','B21_coupled.py --aggregate',
          'B21_extra_inventory.py','B21_graded_inventory.py','B21_density.py','B21_price.py']
    from B21_extension import receipt
    if (WORK/'B21-spectator-crosscheck.json').is_file():jobs+=['B21_spectator.py inventory','B21_spectator.py check']
    if (WORK/'B21-site-separate-check.json').is_file():jobs+=['B21_separate_site.py','B21_separate_check.py']
    if receipt('odd').is_file():jobs+=['B21_odd_metric.py --aggregate']
    if receipt('central').is_file():jobs+=['B21_central_hh.py']
    jobs+=['B21_free_spectrum.py','B21_weight_pairs.py','B21_compiled_site.py','B21_spectator.py check --measured',
           'B21_bare_site.py','B21_null_channels.py','B21_hcc_inputs.py','B21_hcc.py --aggregate','B21_hcc_check.py',
           'B21_coordinate_paths.py extract','B21_path_tables.py','B21_component_flow.py','B21_spectator.py check --component','B21_final_subrow.py']
    for s in jobs:
        print('quick',s,flush=True);checked(s,True)
    return jobs

def main():
    cli=argparse.ArgumentParser();cli.add_argument('mode',choices=('seal','check','quick','full'),default='check',nargs='?')
    mode=cli.parse_args().mode;controls();assert __debug__
    u=scientific();t=perf_counter();files=inventory()
    if mode=='seal':
        # A22's pinned sparse-kernel loader makes the shared SciPy module available.
        import A0012_physical_kernels
        import flint,numpy,scipy
        versions={'python-flint':flint.__version__,'numpy':numpy.__version__,'scipy':scipy.__version__}
        jobs=quick()
        manifest_bytes=(json.dumps(files,sort_keys=True,indent=2)+'\n').encode()
        v=dict(manifest_sha256=sha256(manifest_bytes).hexdigest(),pinned_local_entries=len(files),inherited_A22_manifest_sha256=A22,
               inherited_A22_entries=315,matched_compiled_event_counts=u['matched_full_sews'],nonzero_counts=u['nonzero_full_sews'],
               quick_recomputed=jobs,continuous_stopwatch_receipt=digest(WORK/'B21-time-complete-subrow-benchmark.json'),
               Python=sys.version.split()[0],packages=versions,
               earlier_spinor_ghost_sign='The exploratory unsuffixed ghost-operators archive predates the full local CJS Ward identity. The cjs-suffixed archive and current generator are used in this calculation.')
        seal(MANIFEST,files);seal(VERIFY,v)
    assert read(MANIFEST)==files and read(VERIFY)['manifest_sha256']==digest(MANIFEST)
    if mode=='quick':quick()
    if mode=='full':
        from B21_extension import receipt
        checked('B21_grouped_benchmark.py',True)
        for stage in ('odd','central'):
            if receipt(stage).is_file():checked('B21_extension.py '+stage,True)
        checked('B21_hcc_benchmark.py',True);quick()
    print('B21 files',len(files),'A22 files',315,'manifest',digest(MANIFEST),'receipt',digest(VERIFY),'seconds',round(perf_counter()-t,2),flush=True)

if __name__=='__main__':main()
