"""Evaluate a disjoint marked-leg block using the same rational source code.
The second process has a private checkpoint and reads the first only to
avoid duplicating already-completed marked blocks."""
import inspect,sys
import A0010_collision_run as original
src=inspect.getsource(original.run)
old="p=W/'A0010-3210-collision-Q.json'"
assert src.count(old)==1
src=src.replace(old,"p=W/'A0010-3210-collision-peer-Q.json'")
old="if str(j) in z['summary']:continue"
assert src.count(old)==1
src=src.replace(old,"if str(j) in z['summary'] or complete_in_main(j):continue")
def complete_in_main(j):
    p=original.W/'A0010-3210-collision-Q.json'
    return p.is_file() and str(j) in original.json.loads(p.read_bytes())['summary']
namespace=dict(original.__dict__,complete_in_main=complete_in_main)
exec(compile(src,'<independent marked block>','exec'),namespace)
if __name__=='__main__':namespace['run'](list(map(int,sys.argv[1:])) or [4,5])
