#!/usr/bin/env python3
"""Time inStrain quick_profile on the 12 matched multi-species simulation BAMs."""
from __future__ import annotations
import csv, re, subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
BAM=ROOT/"work/instrain_sim225/multi_bam"
REF=ROOT/"work/instrain_sim225/references_multi"
OUT=ROOT/"results/instrain_sim225"
WORK=Path("/tmp/instrain_multi_timing_20261229r2")
INSTRAIN=ROOT/"tools/instrain191-venv-20261018/bin/instrain"

def parse_time(stderr):
    wall=re.search(r"real\s+([0-9.]+)",stderr)
    rss=re.search(r"^\s*([0-9]+)\s+maximum resident set size",stderr,re.M)
    return float(wall.group(1)) if wall else None,(int(rss.group(1))/1048576 if rss else None)


def run_one(sample):
    bam=BAM/f"{sample}.bam"
    out=WORK/sample
    cmd=[INSTRAIN,"quick_profile","-p","2","-s",str(REF/"multi.stb"),"-o",str(out),str(bam),str(REF/"multi.fna")]
    timed=["/usr/bin/time","-l",*cmd]
    proc=subprocess.run(timed,capture_output=True,text=True)
    wall,rss=parse_time(proc.stderr)
    if proc.returncode!=0:
        raise RuntimeError(f"{sample}: {proc.stderr[-2000:]}")
    return {"sample":sample,"gradient":sample.split("_")[1],"wall_s":wall,"maxrss_mb":rss,"returncode":proc.returncode}

def main():
    samples=[f"depth_{depth}_sample{rep:02d}" for depth in ("low","med","high") for rep in (1,2,3,4)]
    missing=[s for s in samples if not (BAM/f"{s}.bam").is_file()]
    if missing: raise SystemExit(f"missing BAMs: {missing}")
    WORK.mkdir(parents=True,exist_ok=True); records=[]
    with ThreadPoolExecutor(max_workers=4) as ex:
        futures={ex.submit(run_one,s):s for s in samples}
        for i,fut in enumerate(as_completed(futures),1):
            rec=fut.result(); records.append(rec)
            print(f"[{i}/12] {rec['sample']} wall={rec['wall_s']:.2f}s rss={rec['maxrss_mb']:.0f}MB",flush=True)
    fields=["sample","gradient","wall_s","maxrss_mb","returncode"]
    with (OUT/"multi_profiling_runtime.tsv").open("w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=fields,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(records)
    print(OUT/"multi_profiling_runtime.tsv")
if __name__=="__main__":main()
