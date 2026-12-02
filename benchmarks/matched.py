"""Fresh prepared-kernel comparisons. See README for the four NTL binaries."""
import argparse
import csv
import hashlib
import io
import json
import platform
import subprocess
import sys
from pathlib import Path
from time import perf_counter_ns

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "reference"))
from endpoint_shortcuts import evaluate, _lucas_u

P = 1_000_000_007
CASES = (
    ("eighth","half",2), ("eighth","full",2), ("quarter","full",4),
    ("weighted-eighth","full",4), ("power-5","full",8), ("power-5","half+3",8),
)
def py_prepared(case, p, m, chi, modulus, scale):
    """Same prepared inputs as NTL: prime, cutoff, working powers and character."""
    family, cutoff, e = case
    if family == "eighth":
        if cutoff == "half":
            return chi % modulus, ((-1 if m%2 else 1)*pow(2,m,modulus)) % modulus
        return (chi + _lucas_u(p-chi,modulus))%modulus, (-p)%modulus
    h=(p-1)//2
    if cutoff=="half+3":
        num=(-1 if h%2 else 1)*pow(4,h,modulus)
        den=p+1
        for k in range(h+2,m+1):
            num*=2*k-1
            den*=2*k
    else:
        divisor=8 if family=="weighted-eighth" else 4
        num=pow(divisor,-m,modulus)
        den=2*p-1
    unit=num*pow(den,-1,modulus)%modulus
    r=5 if e==8 else 1
    last=pow(unit,r,modulus)
    return scale*(last*pow(2*m+1,r,modulus)%modulus), scale*last

def run(binary, job):
    response=subprocess.run([binary],input=job+"\n",text=True,capture_output=True,check=True)
    records=list(csv.DictReader(io.StringIO(response.stdout)))
    if not records: raise RuntimeError(f"No data from {binary}")
    return records

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    binaries={key:(args.binaries/key).resolve() for key in ("ntl_anchors","harvey_prefix","terminal","benchmark")}
    sums={key:hashlib.sha256(path.read_bytes()).hexdigest() for key,path in binaries.items()}
    with args.output.open("w") as out:
        def save(obj): out.write(json.dumps(obj)+"\n")
        save({"meta":{"python":platform.python_version(),"binary_sha256":sums,
                      "endpoint_batches":5,"observations_per_method_per_batch":8,
                      "primary_protocol":"three paired trials per batch, each immediately after the same kernel; see check_and_summarize.py"}})
        for batch in range(5):
            for i in range(len(CASES)):
                case=CASES[(i+batch)%len(CASES)]
                family,cut,e=case
                m=P-1 if cut=="full" else (P-1)//2+(3 if cut=="half+3" else 0)
                modulus=P**(2 if e==2 else 3)
                scale=1 if e==2 else P**(5 if e==8 else 1)
                chi=1 if P%8 in (1,7) else -1
                expected=evaluate(P,family,cut,e,assume_prime=True)
                def record(method, trial, ns, pair):
                    if tuple(map(int,pair))!=expected: raise AssertionError((case,method,pair,expected))
                    save(dict(study="endpoint",family=family,cut=cut,p=P,m=m,e=e,method=method,
                              batch=batch,trial=trial,ns=ns,sum=str(pair[0]),last=str(pair[1])))
                for j in range(8):
                    start=perf_counter_ns()
                    pair=py_prepared(case,P,m,chi,modulus,scale)
                    t=perf_counter_ns()-start
                    record("python",j,t,pair)
                if e==2:
                    jobs=[("ntl_anchors",f"{P} {m}"),("harvey_prefix",f"{P} 2 {m} 1 8 8")]
                elif e==4:
                    jobs=[("terminal",f"{P} {2 if family=='weighted-eighth' else 0}")]
                else:
                    jobs=[("benchmark",f"{P} {m} 8")]
                for name,query in jobs:
                    for row in run(binaries[name],query):
                        method=row.get("method",name)
                        method="harvey" if "harvey" in method else "ntl"
                        ns=round(1e6*float(row.get("ms",row.get("query_ms"))))
                        record(method,int(row["trial"]),ns,(row["sum"],row["last_term"]))
            out.flush()
        for m in (1000,8000,65536,262144):
            for e in (2,4,6):
                for row in run(binaries["harvey_prefix"],f"2124679 {e} {m} 1 8 8"):
                    save(dict(study="regular",family="eighth",p=2124679,m=m,e=e,method="harvey",
                              trial=int(row["trial"]),ns=round(1e6*float(row["query_ms"])),
                              sum=row["sum"],last=row["last_term"]))

if __name__=="__main__": main()
