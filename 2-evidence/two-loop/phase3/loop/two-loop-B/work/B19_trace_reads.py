"""Record research inputs opened by one replay child, including transitive local imports."""
from importlib.util import source_from_cache
import json
import os
from pathlib import Path
import runpy
import sys

WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
ROOT=TRACK.parent.parent.parent
LEGACY=Path(__file__).resolve().parents[3]/'vendor'/'Codex'/'I8-allorder'
EXT={'.py','.pyc','.cs','.json','.npz','.zip','.gz','.bin','.txt','.yaml','.md','.tex'}


def main():
    output=Path(sys.argv[1]).resolve()
    assert output.parent.parent==WORK and output.parent.name.startswith('check-reads-')
    script=WORK/sys.argv[2]
    assert script.parent==WORK and script.name.startswith('B19_')
    observed=set()
    def audit(event,args):
        if event!='open' or not isinstance(args[0],(str,bytes)):return
        name=os.fsdecode(args[0]);suffix=os.path.splitext(name)[1].lower()
        if suffix not in EXT:return
        if isinstance(args[1],str) and 'r' not in args[1] and '+' not in args[1]:return
        p=Path(name).absolute()
        if suffix=='.pyc':
            try:p=Path(source_from_cache(str(p)))
            except ValueError:return
        if (p.is_relative_to(ROOT) or p.is_relative_to(LEGACY)) and p.is_file():
            if any(z.lower() in ('morning-libs','site-packages') for z in p.parts):return
            temporary=any(part.startswith(('check-reads-','check-pauli-','check-hard-','check-native-')) for part in p.parts)
            if p.name!='STATE.json' and not temporary:
                observed.add(os.path.relpath(p,TRACK).replace('\\','/'))
    sys.addaudithook(audit)
    sys.argv=[str(script),*sys.argv[3:]]
    runpy.run_path(str(script),run_name='__main__')
    output.write_text(json.dumps(sorted(observed)),encoding='utf-8')


if __name__=='__main__':
    main()
