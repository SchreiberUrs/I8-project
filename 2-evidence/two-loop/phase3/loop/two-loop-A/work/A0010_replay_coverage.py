"""Reconcile the completed 29-case run with the subsequently added
rational calculators. All original result files remain byte-identical."""
from replay_A0010 import W,digest,read,controls
from pathlib import Path
import ast,json
def main():
    controls()
    m=read('A0010-certificate-base.json');r=read('A0010-default-replay.json')
    assert r['status']=='passed' and r['source_hashes']==len(m['inputs']) and r['receipt_hashes']==len(m['receipts'])
    assert r['recomputed']==[s for s,out,level in m['cases']]
    changed=[p for p,h in m['inputs'].items() if digest(W/p)!=h]
    assert all(digest(W/p)==h for p,h in m['receipts'].items())
    queue=set(r['recomputed'])|{'replay_A0010.py'};seen=set()
    while queue:
        n=queue.pop()
        if n in seen:continue
        seen.add(n);tree=ast.parse((W/n).read_text('utf-8-sig'))
        for node in ast.walk(tree):
            names=([a.name for a in node.names] if isinstance(node,ast.Import) else [node.module] if isinstance(node,ast.ImportFrom) and node.module else [])
            for name in names:
                file=name.split('.')[0]+'.py'
                if file in m['inputs']:queue.add(file)
    assert not set(changed)&seen
    a=read('A0010-attachment-replay.json')
    assert a['status']=='passed' and a['seven_wave_attachment_records_recomputed']==588
    return dict(original_sources=len(m['inputs']),original_receipts=len(m['receipts']),arithmetic_cases=len(r['recomputed']),
                revised_sources_outside_static_case_dependencies=changed,unchanged_case_dependency_scripts=len(seen),
                prior_result_files_with_hash_change=0,recomputed_modular_attachment_records=588)
if __name__=='__main__':print(json.dumps(main(),indent=2))
