"""Time coefficient generation. Set WORKBENCH_TEST_BINARY and optionally WORKBENCH_TEST_CHROMIUM."""
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import tempfile
import time
from urllib.request import Request, urlopen
from playwright.sync_api import sync_playwright

package = Path(__file__).resolve().parents[2]
with tempfile.TemporaryDirectory() as tmp, sync_playwright() as pw:
    path=Path(os.environ["WORKBENCH_TEST_BINARY"])
    exe=Path(tmp)/path.name
    shutil.copy2(path,exe)
    shutil.copy2(next(package.glob("*.html")),tmp)
    proc=subprocess.Popen([str(exe),"-no-browser"],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    try:
        for line in proc.stdout:
            m=re.search(r"http://127\.0\.0\.1:\d+",line)
            if m: break
        else: raise RuntimeError("native service failed to start")
        url=m.group()
        browser=pw.chromium.launch(executable_path=os.environ.get("WORKBENCH_TEST_CHROMIUM"),args=["--no-sandbox"])
        page=browser.new_page()
        page.add_script_tag(path=str(package/"source/web/modular-forms.js"))
        print("form,B,engine,median_ms")
        for name,factors in [("Level 8",[[2,4],[4,4]]),("Delta",[[1,24]]),("Power 48",[[1,48]])]:
            for bound in [500,10000,40000]:
                for kind in (["standalone","native"] if bound<=10000 else ["native"]):
                    times=[]
                    for _ in range(4):
                        if kind=="standalone":
                            ms=page.evaluate("async ([f,b])=>{const t=performance.now();await modularForms.generate(f,b);return performance.now()-t}",[factors,bound])
                        else:
                            body=json.dumps({"factors":factors,"bound":bound}).encode()
                            req=Request(url+"/api/modular/eta",data=body,headers={"Origin":url,"Content-Type":"application/json"})
                            t=time.perf_counter()
                            with urlopen(req) as response:
                                result=json.load(response)
                            ms=1000*(time.perf_counter()-t)
                            assert "coefficients" in result
                        times.append(ms)
                    print(f"{name},{bound},{kind},{statistics.median(times[1:]):.2f}",flush=True)
    finally:
        proc.terminate();proc.wait(timeout=15)
