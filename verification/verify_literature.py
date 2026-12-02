"""Audit the workbench residues with direct binomial sums and separate RHS formulas."""
import argparse
import subprocess
import tempfile
import json
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import isqrt
from pathlib import Path
from sympy import bernoulli

pack = Path(__file__).resolve().parents[1] / "workbench/experiments"

def modular(value, M):
    return int(value.numerator)*pow(int(value.denominator),-1,M)%M

def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))

def prime_input(text, restrict):
    values=set()
    for item in text.replace(","," ").split():
        left, *right=map(int,item.split(".."))
        for p in range(left,(right[0] if right else left)+1):
            if prime(p) and (not restrict or p%int(restrict)==1):
                values.add(p)
    return values

# Integer binomial coefficients used in the small and medium direct checks.
cb=[1]
for k in range(8421):
    cb.append(cb[-1]*(4*k+2)//(k+1))

@lru_cache(maxsize=None)
def exact_sums(p, exponent, cutoff, family):
    M=p**exponent
    if cutoff>8421:
        assert family=="ramanujan" and p==2124679
        # The main native path uses block products here. This independent
        # check instead walks the terms of the sum one at a time.
        inverse=pow(4,-1,M)
        scale=inverse
        U=1
        total=1
        for k in range(1,cutoff+1):
            U=U*(2*k-1)*pow(2*k,-1,M)%M
            last=pow(U,3,M)*scale%M
            total=(total+(6*k+1)*last)%M
            scale=scale*inverse%M
        return total,last
    denominator,weight,coef = {
        "fibonacci":(-1,lambda k:1,lambda k:cb[k]),
        "cube":(64,lambda k:1,lambda k:cb[k]**3),
        "quarter":(4,lambda k:1,lambda k:cb[k]),
        "kilbourn":(256,lambda k:1,lambda k:cb[k]**4),
        "ramanujan":(256,lambda k:6*k+1,lambda k:cb[k]**3),
        "gz-proved":(-256,lambda k:10*k*k+6*k+1,lambda k:cb[k]**5),
        "catalan":(64,lambda k:1,lambda k:(cb[k]//(k+1))**3),
        "gz-35":(81,lambda k:35*k+8,lambda k:cb[k]**2*cb[2*k]),
        "gz-205":(-1,lambda k:205*k*k+160*k+32,lambda k:cb[k]**5),
        "sun-fourth":(256,lambda k:4*k+1,lambda k:cb[k]**4),
        "bauer":(-64,lambda k:4*k+1,lambda k:cb[k]**3),
        "sun-81":(81,lambda k:1,lambda k:(cb[k]//(k+1))*cb[k]*cb[2*k]),
    }[family]
    inverse=pow(denominator,-1,M)
    scale=1
    total=0
    for k in range(cutoff+1):
        last=coef(k)*scale%M
        total=(total+last*weight(k))%M
        scale=scale*inverse%M
    return total,last

def gauss_a(p):
    for x in range(1,isqrt(p)+1,2):
        y=isqrt(p-x*x)
        if x*x+y*y==p:
            return x if x%4==1 else -x
    raise ValueError(p)

def unit_root(trace, norm, p, e):
    """Digit lifting in the simple-root case with derivative a unit."""
    root=trace%p
    for j in range(1,e):
        scale=p**j
        defect=(root*root-trace*root+norm)//scale
        digit=(-defect*pow(2*root-trace,-1,p))%p
        root+=digit*scale
    assert (root*root-trace*root+norm)%p**e==0
    return root

@lru_cache(maxsize=None)
def B(index):
    return Fraction(bernoulli(index))

def F(n):
    a,b=0,1
    for _ in range(n):
        a,b=b,a+b
    return a

# Verify the supplied coefficients by the logarithmic derivative recurrence
# for f(q)/q. The setup generator independently multiplies the eta factors.
sigma=[0]*250
for d in range(1,len(sigma)):
    for n in range(d,len(sigma),d):
        sigma[n]+=d
eta=[1]
for n in range(1,250):
    numerator=-sum((4*sigma[j]+(8*sigma[j//2] if j%2==0 else 0))*eta[n-j]
                   for j in range(1,n+1))
    assert numerator%n==0
    eta.append(numerator//n)

families={
    1:"fibonacci",2:"cube",3:"cube",4:"kilbourn",5:"ramanujan",6:"gz-proved",7:"catalan",
    8:"gz-35",9:"gz-205",10:"sun-fourth",11:"kilbourn",12:"kilbourn",13:"cube",14:"bauer",
    15:"ramanujan",16:"ramanujan",17:"sun-81",
}
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--binary", type=Path, required=True, help="Workbench 2.4.0 executable for this operating system")
binary = parser.parse_args().binary.resolve(strict=True)
setups = sorted(pack.glob("[0-9][0-9]-*.json"))
assert [int(f.name[:2]) for f in setups] == list(range(1, 18))
total = 0
for file in setups:
    ID=int(file.name[:2])
    c=json.loads(file.read_text())["setup"]
    e=c["a"]["exponent"]
    with tempfile.TemporaryDirectory() as tmp:
        journal = Path(tmp) / "results.jsonl"
        run = subprocess.run([str(binary), "-run", str(file), "-workers", "2", "-output", str(journal)], capture_output=True, text=True)
        if run.returncode:
            raise SystemExit(run.stderr or run.stdout or str(file))
        header, *batches = map(json.loads, journal.read_text().splitlines())
        assert header["type"] == "header" and header["engineVersion"] == "2.4.0" and not header.get("hitsOnly")
        native = [row for batch in batches for row in batch["rows"]]
    expected = prime_input(c["primes"], c["filter"])
    assert len(native) == len(expected) and {int(r["p"]) for r in native} == expected
    for r in native:
        p=int(r["p"])
        M=p**e
        sign=(-1)**((p-1)//2)
        cut=(p-1)//2 if ID in (5,15,16) else p-1
        ss,tt=exact_sums(p,e,cut,families[ID])
        assert (int(r["a"]["m"]),int(r["a"]["sum"]),int(r["a"]["last"]))==(cut,ss,tt),(file,p,r["a"])
        left=ss
        if ID==1:
            chi=1 if p%5 in (1,4) else -1
            right=chi*(1-2*F(p-chi))
        elif ID==2:
            x=gauss_a(p)
            right=modular(4*x*x-2*p-Fraction(p*p,4*x*x),M)
        elif ID==3:
            quarter=(p-3)//4
            BSum,BLast=exact_sums(p,e,quarter,"quarter")
            assert (int(r["b"]["m"]),int(r["b"]["sum"]),int(r["b"]["last"]))==(quarter,BSum,BLast)
            right=modular(Fraction(-p*p,4*cb[quarter]**2),M)
        elif ID in (4,11,12):
            a_p=eta[(p-1)//2]
            assert int(r["compare"]["invariants"]["ap"]["value"])==a_p
            right=a_p if ID in (4,11) else unit_root(a_p,p**3,p,e)
        elif ID==5:
            right=modular(sign*(p+Fraction(7*p**4,24)*B(p-3)),M)
        elif ID==6:
            right=p*p
        elif ID==7:
            x=gauss_a(p)
            left=ss-tt
            assert tt%p!=0
            right=modular(8+Fraction(6*p*p,x*x),M)
        elif ID==8:
            right=8*p
        elif ID==9:
            right=32*p*p
        elif ID==10:
            right=modular(p+Fraction(7*p**4,6)*B(p-3),M)
        elif ID==13:
            right=unit_root(2*gauss_a(p),p,p,e)**2
        elif ID==14:
            BSum,BLast=exact_sums(p,e,(p-1)//2,"bauer")
            assert (int(r["b"]["m"]),int(r["b"]["sum"]),int(r["b"]["last"]))==((p-1)//2,BSum,BLast)
            right=BSum
        elif ID in (15,16):
            right=sign*p
        else:
            assert ID==17 and p%7 in (1,2,4)
            y2=int(c["traces"][str(p)])
            x2=p-7*y2
            assert y2>0 and x2>=0 and isqrt(y2)**2==y2 and isqrt(x2)**2==x2
            right=modular(-Fraction(100*y2,3)+2*p-p*p,M)
        delta=(left-right)%M
        valuation=0
        remaining=delta
        while valuation<e and not remaining%p:
            remaining//=p
            valuation+=1
        comp=r["compare"]
        assert (int(comp["left"]),int(comp["right"]),int(comp["difference"]),
                comp["precision"],comp["valuation"],comp["valuationExact"],comp["firstDifferingDigit"])==(
                    left%M,right%M,delta,e,valuation,bool(delta),(valuation+1 if delta else None)),(file,p,comp)
        assert r["status"]==("Differs" if delta else "Agrees")
    total+=len(native)
    print(file.name,"verified",len(native),"prime rows")
assert total == 1392
print("Total independently verified comparison rows", total)
