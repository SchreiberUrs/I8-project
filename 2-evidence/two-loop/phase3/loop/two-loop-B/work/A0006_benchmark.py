"""Measure fresh processes on this machine. Times are integer nanoseconds; memory is bytes."""
from pathlib import Path
import ctypes as C
from ctypes import wintypes as W
import json, os, platform, statistics, subprocess, sys, time

class Memory(C.Structure):
    _fields_=[('cb',W.DWORD),('PageFaultCount',W.DWORD)]+[(s,C.c_size_t) for s in (
        'PeakWorkingSetSize','WorkingSetSize','QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage',
        'QuotaPeakNonPagedPoolUsage','QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage','PrivateUsage')]
def memory():
    if os.name!='nt':
        import resource
        return 1024*resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    counter=Memory();counter.cb=C.sizeof(counter)
    kernel=C.WinDLL('kernel32',use_last_error=True);kernel.GetCurrentProcess.restype=W.HANDLE
    api=C.WinDLL('psapi',use_last_error=True)
    api.GetProcessMemoryInfo.argtypes=[W.HANDLE,C.POINTER(Memory),W.DWORD]
    if not api.GetProcessMemoryInfo(kernel.GetCurrentProcess(),C.byref(counter),counter.cb):raise C.WinError()
    return counter.PeakWorkingSetSize
def controls():
    root=Path(__file__).resolve().parents[1]
    if any((p/f).is_file() for p in (root,root.parent) for f in ('STOP','PAUSE')):raise SystemExit('Control file present')
def worker():
    import A0006_seven_markings as seven
    start=time.perf_counter_ns();cpu=time.process_time_ns()
    record=seven.benchmark()
    return dict(kernel_ns=time.perf_counter_ns()-start,cpu_ns=time.process_time_ns()-cpu,
                peak_RSS_bytes=memory(),result=record['period']['finite_over_pi'],terms=record['nonempty_marking_terms'])
def main():
    if '--worker' in sys.argv:
        print(json.dumps(worker()));return
    trials=[]
    for _ in range(7):
        controls();start=time.perf_counter_ns()
        run=subprocess.run([sys.executable,'-X','utf8','-B',str(Path(__file__).resolve()),'--worker'],
                           stdout=subprocess.PIPE,check=True)
        q=json.loads(run.stdout);q['process_ns']=time.perf_counter_ns()-start;trials.append(q)
    assert len({x['result'] for x in trials})==len({x['terms'] for x in trials})==1
    print(json.dumps(dict(cpu_count=os.cpu_count(),platform=platform.platform(),trials=trials,
        median={key:int(statistics.median(t[key] for t in trials)) for key in
                ('kernel_ns','process_ns','cpu_ns','peak_RSS_bytes')}),indent=2))
if __name__=='__main__':main()
