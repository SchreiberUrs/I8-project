"""Commit B's receipts with retries for transient sync-client sharing conflicts."""
from pathlib import Path
from time import sleep
import os,json
def save(path,data):
    path=Path(path);tmp=path.with_name(path.name+'.next')
    tmp.write_text(json.dumps(data,separators=(',',':'))+'\n')
    for n in range(100):
        try:os.replace(tmp,path);return
        except PermissionError:
            if n==99:raise
            sleep(min(.05*(n+1),.5))
