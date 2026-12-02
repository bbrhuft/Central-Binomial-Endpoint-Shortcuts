"""Measure the two shipped coefficient generators at a common output boundary."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import statistics
import subprocess
import tempfile

from playwright.sync_api import sync_playwright

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parent / "workbench"
FORMS = {"level8": [[2,4],[4,4]], "delta": [[1,24]]}
MEASURE = """async ([mode,factors,bound]) => {
  const start = performance.now();
  let result;
  if (mode === "html") {
    const s = await modularForms.generate(factors,bound);
    result = {offset24:s.offset24,coefficients:s.coefficients.map(String)};
  } else {
    const response = await fetch("/api/modular/eta",{method:"POST",
      headers:{"Content-Type":"application/json"},body:JSON.stringify({factors,bound})});
    if (!response.ok) throw Error(await response.text());
    result = await response.json();
  }
  const elapsed = performance.now()-start;
  return {elapsed,result};
}"""


def verify_full_series(factors, bound, result):
    """Check all terms via the exact logarithmic derivative of the defining product."""
    shift = sum(d*r for d,r in factors)
    coeff = list(map(int,result["coefficients"]))
    length = max(0,bound-(shift+23)//24+1)
    assert result["offset24"] == shift and len(coeff) == length and coeff[0] == 1
    sigma = [0]*length
    for d in range(1,length):
        for j in range(d,length,d):
            sigma[j] += d
    log_derivative = [0]*length
    for d,r in factors:
        for j in range(d,length,d):
            log_derivative[j] -= r*d*sigma[j//d]
    derivative = [n*c for n,c in enumerate(coeff)]
    # For G = sum c_n x^n and L = xG'/G, test G*L = xG' through length-1.
    # Choose base 2^(8w) strictly larger than each possible low-degree error.
    # Divisibility by base^length then implies coefficientwise equality by induction.
    error_bound = length*max(map(abs,coeff))*(1+max(map(abs,log_derivative)))
    w = max(1,(error_bound.bit_length()+7)//8)
    def pack(values):
        pos=b"".join(max(v,0).to_bytes(w,"little") for v in values)
        neg=b"".join(max(-v,0).to_bytes(w,"little") for v in values)
        return int.from_bytes(pos,"little")-int.from_bytes(neg,"little")
    assert (pack(coeff)*pack(log_derivative)-pack(derivative)) % (1 << (8*w*length)) == 0


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary",required=True,type=Path,help="Workbench 2.4.0 executable built for this host")
    parser.add_argument("--chromium",default=os.environ.get("WORKBENCH_TEST_CHROMIUM"))
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    html=RELEASE/"Central-Binomial-Endpoint-Workbench-Extended.html"
    raw=[]; checked={}; verify={}
    with tempfile.TemporaryDirectory() as tmp,sync_playwright() as pw:
        exe=Path(tmp)/args.binary.name
        shutil.copy2(args.binary,exe);shutil.copy2(html,Path(tmp)/html.name)
        proc=subprocess.Popen([str(exe),"-no-browser","-workers","1"],
                              stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        try:
            for line in proc.stdout:
                m=re.search(r"http://127\.0\.0\.1:\d+",line)
                if m:break
            else:raise RuntimeError("The native service did not start")
            browser=pw.chromium.launch(executable_path=args.chromium,
                                       args=["--no-sandbox","--disable-background-timer-throttling"])
            version=browser.version
            tabs={"html":browser.new_page(),"native":browser.new_page()}
            tabs["html"].goto(html.as_uri());tabs["native"].goto(m.group())
            assert tabs["native"].locator("#nativeStatus").inner_text()=="Native backend available"
            for form,factors in FORMS.items():
                for bound in [500,10000,40000]:
                    modes=["html","native"] if bound<=10000 else ["native"]
                    for trial in range(-2,9):
                        for mode in (modes if trial%2==0 else modes[::-1]):
                            page=tabs[mode];page.bring_to_front()
                            obs=page.evaluate(MEASURE,[mode,factors,bound]);result=obs["result"]
                            data=json.dumps([result["offset24"],result["coefficients"]],separators=(",",":")).encode()
                            digest=hashlib.sha256(data).hexdigest()
                            key=(form,bound)
                            assert checked.setdefault(key,digest)==digest, (key,mode)
                            verify[key]=result
                            raw.append(dict(form=form,bound=bound,engine=mode,trial=trial,
                                            milliseconds=obs["elapsed"],sha256=digest))
            browser.close()
        finally:
            proc.terminate();proc.wait(timeout=15)
    for (form,bound),result in verify.items():
        verify_full_series(FORMS[form],bound,result)
    summary=[]
    for f,b in checked:
        for mode in ("html","native"):
            times=[r["milliseconds"] for r in raw if (r["form"],r["bound"],r["engine"])==(f,b,mode) and r["trial"]>=0]
            if times:
                q1,med,q3=statistics.quantiles(times,n=4,method="inclusive")
                summary.append(dict(form=f,bound=b,engine=mode,q1=q1,median=med,q3=q3,iqr=q3-q1))
    cpu=platform.processor()
    if Path("/proc/cpuinfo").exists():
        m=re.search(r"^model name\s*:\s*(.+)",Path("/proc/cpuinfo").read_text(),re.M)
        if m:cpu=m.group(1)
    data=dict(release="2.4.0",chromium=version,system=platform.system(),machine=platform.machine(),
              cpu=cpu,workers=1,warmups=2,repetitions=9,quantiles="inclusive",
              html_sha256=hashlib.sha256(html.read_bytes()).hexdigest(),trials=raw,summary=summary)
    args.output.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(summary,indent=1))


if __name__=="__main__":
    main()
