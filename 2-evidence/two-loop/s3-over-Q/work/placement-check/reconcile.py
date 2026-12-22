"""Summarize CPU time of completed batches without double counting exact replay."""
import json
from schedule import R,ROOT,data,write,unit_check
def read(path):return json.loads(path.read_text())
def main():
    for i in range(len(data["units"])):assert unit_check(i)
    primary=sum(read(f)["cpu"] for pat in ("p-*.json","u-*.json") for f in R.glob(pat))
    replay=sum(read(f)["cpu"] for f in (R/"rational-replay").glob("*.json"))
    write(R/"accounting.json",dict(measured_cpu_seconds=primary,scope="process CPU time inside all accepted primary comparison batches",excludes="startup, compilation, interrupted work"))
    write(R/"backfill-accounting.json",dict(cpu_seconds=replay,scope="process CPU time inside accepted rational replay batches"))
if __name__=="__main__":main()

