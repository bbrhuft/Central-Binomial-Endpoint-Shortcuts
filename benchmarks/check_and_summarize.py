"""Validate all measured pairs and the bounded relation search, then summarize.
Run from any directory after regenerating the three revision data files.
"""
import argparse
import json
from collections import defaultdict
from functools import reduce
from itertools import product
from math import comb, gcd, isqrt
from pathlib import Path
from statistics import median, quantiles
import sys

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/"verification"))
from verify_case_studies import signed_quarter_harmonic, legendre
sys.path.insert(0,str(HERE/"reference"))
from endpoint_shortcuts import evaluate

def paired_indices(e,method):
    # The two original alternating drivers use opposite phase conventions.
    if e==4 and method=="ntl" or e==8 and method=="harvey":
        return (2,4,6)
    return (3,5,7)

def summary(data):
    q1,_,q3=quantiles(data,n=4,method="inclusive")
    return {"n":len(data),"median_ns":median(data),"q1_ns":q1,"q3_ns":q3}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    rd=args.results
    def loadlines(name): return [json.loads(l) for l in (rd/name).read_text().splitlines()]
    stats,pairs=defaultdict(list),{}
    def pair(r,f=None):
        key=(f or r["family"],int(r["p"]),int(r["m"]),r["e"])
        actual=(str(r["sum"]),str(r["last"]))
        if key in pairs: assert pairs[key]==actual,(key,actual,pairs[key])
        pairs[key]=actual
        return key
    matched=loadlines("matched-controls.jsonl")
    assert len(matched)==1+6*3*5*8+12*8
    for r in matched[1:]:
        key=pair(r)
        if r["study"]=="endpoint":
            if r["trial"] in paired_indices(r["e"],r["method"]):
                stats[("endpoint",*key,r["method"])].append(r["ns"])
            if r["method"]=="ntl" and r["cut"]=="full" and r["family"] in ("power-5","quarter") and r["trial"]:
                preceding=("self" if r["trial"]%2==(0 if r["e"]==4 else 1) else "product")
                stats[("ordering",*key,preceding)].append(r["ns"])
        elif r["trial"]:
            stats[("series",*key,"harvey")].append(r["ns"])
    native=loadlines("native-2.2.0.jsonl")
    assert len(native)==384
    for r in native:
        key=pair(r)
        if r["trial"]:
            stats[("series",*key,r["method"])].append(r["ns"])
        if r["family"] in ("regular","singular"):
            p,m,e=r["p"],r["m"],r["e"]
            t=pow(2,m,p**e)
            assert pairs[key]==(str((2*t-1)%p**e),str(t))
    answers=json.loads((HERE/"verification/records/independent-cases.json").read_text())["ramanujan"]
    for row in answers:
        assert pairs[("ramanujan",int(row["p"]),int(row["m"]),6)]==(row["sum"],row["last"])
    web=json.loads((rd/"standalone-2.2.1.json").read_text())
    for r in web["timing"]["results"]:
        f="eighth" if r["family"]=="series" else r["family"]
        key=pair(r,f)
        if r["family"]!="series":
            mixed=r.get("mode")=="mixed"
            reference=evaluate(int(r["p"]),f,r["cut"],r["e"],assume_prime=True,mixed_precision=mixed)
            if mixed: reference=(reference.sum,reference.last_term)
            assert pairs[key]==tuple(map(str,reference))
        assert len(r["trials_ms"])==20
        results=[t*1e6/r["batch"] for t in r["trials_ms"][5:]]
        stats[("browser",*key,"chromium")]=results
    # Compare independent exact binomials and an independently recovered signed
    # square component and unit root with every row of the general-quarter fit.
    quarter=web["quarter"]; fit=quarter["relation"]
    rows=quarter["measurements"]
    assert [int(r["p"]) for r in rows]==[p for p in range(17,510,4) if all(p%k for k in range(2,isqrt(p)+1))]
    for row in rows:
        p=int(row["p"]); q=p//4; M=p**4
        a=next(x for x in range(-isqrt(p),isqrt(p)+1) if x%4==1 and isqrt(p-x*x)**2==p-x*x)
        root=2*a%p
        for exp in (1,2,3):
            lift=(-(root*root-2*a*root+p)//p**exp)*pow(2*root-2*a,-1,p)%p
            root+=lift*p**exp
        n=comb(2*q,q)*pow(root*legendre(2,p)*pow(2,2*q,M),-1,M)%M
        euler=signed_quarter_harmonic(p)
        c=euler*pow(4,-1,p)%p
        assert (n-1-c*p*p)%p**3==0
        assert [int(row[k]) for k in ("N","E","coefficient","d","fermat")]==[
            n,euler,c,((n-1-c*p*p)//p**3)%p,(pow(2,p-1,p*p)-1)//p]
    train={int(x) for x in fit["training"]}
    holdout={int(x) for x in fit["holdout"]}
    assert len(train)==31 and len(holdout)==12 and not train&holdout
    eligible=[r for r in rows if int(r["p"]) in train]
    training=verified=box=0
    for a,b,c in product(range(-8,9),repeat=3):
        for den in range(1,9):
            if reduce(gcd,[a,b,c,den])!=1: continue
            box+=1
            def satisfies(r):
                p=int(r["p"])
                return den%p and (a+b*int(r["fermat"])+c*int(r["E"])-den*int(r["d"]))%p==0
            if all(satisfies(r) for r in eligible):
                training+=1
                verified+=all(satisfies(r) for r in rows)
    assert fit["complete"] and (training,verified)==(fit["trainMatches"],fit["allMatches"])==(0,0)
    # Derive a second positive lattice-enumeration fixture by explicit box search when present.
    if "lattice_checks" in web:
        for fix in web["lattice_checks"]:
            result=fix["fit"]; H=fix["height"]; tr=fix["training"]; ho=fix["holdout"]
            w=len(tr[0]["x"]); matches=[]
            for nums in product(range(-H,H+1),repeat=w):
                for den in range(1,H+1):
                    if reduce(gcd,nums,den)!=1: continue
                    def ok(r):
                        p=int(r["p"]); return den%p and (sum(n*int(x) for n,x in zip(nums,r["x"]))-den*int(r["d"]))%p==0
                    if all(ok(r) for r in tr):matches.append(all(ok(r) for r in ho))
            assert result["complete"] and (len(matches),sum(matches))==(result["trainMatches"],result["allMatches"])
    output=dict(primitive_vectors=box,quarter_rows=len(rows),statistics=[
        dict(study=k[0],family=k[1],p=k[2],m=k[3],e=k[4],method=k[5],**summary(s))
        for k,s in sorted(stats.items())])
    if args.output: args.output.write_text(json.dumps(output,indent=2)+"\n")
    else: print(json.dumps(output,indent=2))
if __name__=="__main__": main()
