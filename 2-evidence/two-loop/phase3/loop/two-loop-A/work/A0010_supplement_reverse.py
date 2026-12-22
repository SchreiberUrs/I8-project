"""Finish the expensive last marked block from the opposite angular end.

This runner resumes the primary checkpoint after its initial three marks
are complete. The peer retains sole ownership of its separate checkpoint.
All physical roots use the same angular direction and unmodified read.
"""
import inspect,json,time
import A0010_collision_run as original
def peer_row(k,signature,direction):
    f=original.W/'A0010-3210-collision-peer-Q.json'
    for attempt in range(5):
        try:z=json.loads(f.read_bytes());break
        except (PermissionError,json.JSONDecodeError):time.sleep(.2)
    else:return None
    assert z['source']==signature
    row=z['values'].get(k)
    if row:assert row['direction']==direction
    return row
src=inspect.getsource(original.run)
replacements=[
    ("for th,d in z0['common_angular_charts'][str(j)]:","for th,d in reversed(z0['common_angular_charts'][str(j)]):"),
    ("for i in range(7):","for i in reversed(range(7)):"),
    ("if key not in z['values']:\n                    L,B", "if key not in z['values']:\n                    old=peer_row(key,sig,d)\n                    if old is not None:z['values'][key]=old;save()\n                if key not in z['values']:\n                    L,B")]
for a,b in replacements:
    assert src.count(a)==1,a
    src=src.replace(a,b)
ns=dict(original.__dict__,peer_row=peer_row)
exec(compile(src,'<reversed marked block>','exec'),ns)
if __name__=='__main__':
    original.controls()
    z=json.loads((original.W/'A0010-3210-collision-Q.json').read_bytes())
    assert {'3','5','6'}<=z['summary'].keys()
    ns['run']([4])
