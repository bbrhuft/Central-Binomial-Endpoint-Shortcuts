"""Check actual browser controls. Point WORKBENCH_TEST_BINARY at a host-native build."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from playwright.sync_api import sync_playwright

package = Path(__file__).resolve().parents[2]
page_name = "Central-Binomial-Endpoint-Workbench-Extended.html"
studies = package / "experiments"
tmp = tempfile.TemporaryDirectory()
out = Path(os.environ.get("WORKBENCH_TEST_OUT", tmp.name)).resolve()
out.mkdir(parents=True,exist_ok=True)
binary = os.environ.get("WORKBENCH_TEST_BINARY")
errors = []

def setup(page, obj):
    if isinstance(obj,Path):
        obj = json.loads(obj.read_text(encoding="utf-8"))
    page.locator("#setupFile").set_input_files({"name":"example.json","mimeType":"application/json","buffer":json.dumps(obj).encode()})
    page.wait_for_function("document.querySelector('#status').textContent.startsWith('Setup loaded')")
def run(page):
    page.click("#run")
    page.wait_for_function("!document.querySelector('#run').disabled && !document.querySelector('#latex').disabled",timeout=300000)
def download(page, button, filename):
    with page.expect_download() as job:
        page.click(button)
    job.value.save_as(out / filename)
    return (out / filename).read_text(encoding="utf-8-sig")
def data(page):
    return page.locator("#rows tr").evaluate_all("(rs)=>rs.map(tr=>Array.from(tr.cells,td=>td.textContent))")
def launch(browser,url):
    page=browser.new_page(viewport={"width":1370,"height":920},accept_downloads=True)
    page.on("pageerror",lambda e: errors.append(str(e)))
    page.goto(url)
    assert page.locator("#run").is_enabled()
    return page

with sync_playwright() as pw:
    chrome=os.environ.get("WORKBENCH_TEST_CHROMIUM")
    browser=pw.chromium.launch(executable_path=chrome,args=["--no-sandbox"])
    page=launch(browser,(package/page_name).as_uri())
    assert page.locator("#nativeStatus").inner_text()=="Standalone HTML"
    # Accept legacy setups and derive the correct columns from the mathematical query.
    vandiver=json.loads((studies/"vandiver-quarter-theorem-3-2.json").read_text())
    legacy=json.loads(json.dumps(vandiver));legacy["setup"].pop("analysis");legacy["setup"]["primes"]="149,241"
    setup(page,legacy);run(page)
    assert [r[3:6] for r in data(page)]==[["37","67","p^4"],["60","78","p^4"]],data(page)
    page.click("#columnOptions summary");page.select_option("#columnKind","difference");page.select_option("#columnPower","3");page.click("#columnAdd")
    assert [r[-2] for r in data(page)]==["0","0"]
    page.click("#tabAnalysis");page.fill("#fitBasis","1\nq(3)");page.fill("#fitHeight","144");page.fill("#fitPower","2")
    page.click("#tabWork");saved=json.loads(download(page,"#save","roundtrip.json"))
    assert saved["setup"]["analysis"]["basis"]==["1","q(3)"] and saved["setup"]["analysis"]["height"]==144
    assert saved["setup"]["analysis"]["columns"][-1]=="difference:3"
    assert saved["experiment"]["sources"]==legacy["experiment"]["sources"]
    result=json.loads(download(page,"#json","vandiver-browser.json"))
    download(page,"#latex","vandiver-browser.tex")
    csv=download(page,"#csv","vandiver-browser.csv");assert "Coefficient of p^3 in Nₚ" in csv
    setup(page,saved);assert data(page)==[]
    page.click("#tabAnalysis");assert page.input_value("#fitHeight")=="144";assert page.input_value("#fitBasis")=="1\nq(3)"
    page.click("#tabWork");page.locator("#resultFile").set_input_files(str(out/"vandiver-browser.json"))
    page.wait_for_function("document.querySelector('#status').textContent.includes('rows loaded')")
    assert [r[4] for r in data(page)]==["67","78"]
    assert page.locator("#fitHeight").input_value()=="144"
    sun=studies/"sun-half-euler-signs.json";setup(page,sun);run(page);page.click("#tabAnalysis")
    page.click("#checkBasis");page.wait_for_function("!document.querySelector('#checkBasis').disabled")
    assert "distinguishable" in page.locator("#basisNotice").inner_text()
    page.click("#fit");page.wait_for_function("!document.querySelector('#fitExport').disabled")
    mixed=json.loads(download(page,"#fitExport","sun-mixed.json"))["fit"]
    assert len(mixed["training"])==38 and len(mixed["holdout"])==15
    assert mixed["allMatches"]==1 and list(map(int,mixed["candidates"][0]["numerators"]))==[1,0]
    assert int(mixed["candidates"][0]["denominator"])==4
    page.click("#tabWork");sun_report=download(page,"#latex","sun-fit.tex")
    assert "Fitted discrepancy digit" in sun_report and "Holdout primes" in sun_report and "FinckePohst1985" in sun_report
    page.click("#tabAnalysis")
    page.click("#builder summary");page.select_option("#builderWeight","2")
    for label in ["leg(-2,p)*E","chi*E"]:
        page.locator("#builderCandidates").get_by_label(label,exact=True).check()
    page.click("#builderUse");assert set(page.input_value("#fitBasis").splitlines())=={"chi*E","leg(-2,p)*E"}
    page.click("#tabWork");page.select_option("#filter","4");run(page);page.click("#tabAnalysis");page.click("#fit")
    page.wait_for_function("!document.querySelector('#fitAnyway').hidden")
    assert "all 18 training primes" in page.locator("#basisNotice").inner_text()
    page.click("#fitAnyway");page.wait_for_function("!document.querySelector('#fitExport').disabled")
    assert json.loads(download(page,"#fitExport","sun-split.json"))["fit"]["allMatches"]>1
    page.click("#tabWork")
    setup(page,studies/"14-bauer-full-half-tail-p8.json");run(page);page.click("#tabAnalysis")
    msg=page.locator("#chanceNumbers").inner_text()
    assert "2 of 166" in msg and "1.36475" in msg and "39.98%" in msg,msg
    assert "5, 53" in page.locator("#chanceDetails").inner_text()
    assert page.locator("#valuationPlot").is_visible()
    page.click("#tabWork");download(page,"#latex","bauer-browser.tex")
    if os.environ.get("WORKBENCH_TEST_OUT"):
        page.click("#tabAnalysis");page.screenshot(path=str(out/"bauer-analysis.png"),full_page=True);page.click("#tabWork")
    # Precision of the comparison can be smaller than the query exponent.
    short=json.loads(json.dumps(legacy));short["setup"]["right"]="1+p^2*E/4";setup(page,short);run(page)
    assert all(r[4]=="Insufficient precision" for r in data(page)),data(page)
    badselection=json.loads(json.dumps(result));badselection["manifest"]["hitsOnly"]=True
    page.locator("#resultFile").set_input_files({"name":"selected.json","mimeType":"application/json","buffer":json.dumps(badselection).encode()})
    page.wait_for_function("document.querySelector('#status').textContent.includes('rows loaded')")
    page.click("#tabAnalysis");assert "hits only" in page.locator("#chanceNumbers").inner_text()
    print("Standalone: legacy and saved setups, restored results, CSV and LaTeX, mixed/split Sun fits, Bauer 2/166, precision and hits-only checks passed.",flush=True)
    if binary:
        exe=Path(binary).resolve()
        native=out/("native.exe" if os.name=="nt" else "native")
        shutil.copy2(exe,native);shutil.copy2(package/page_name,out/page_name)
        proc=subprocess.Popen([str(native),"-no-browser","-workers","2"],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        try:
            while True:
                line=proc.stdout.readline()
                if not line:raise RuntimeError("native service exited before printing URL")
                address=re.search(r"http://127\.0\.0\.1:\d+",line)
                if address:break
            win=launch(browser,address.group());assert win.locator("#nativeStatus").inner_text()=="Native backend available"
            setup(win,vandiver);run(win);answer=data(win)
            assert [r[3:6] for r in answer]==[["37","67","p^4"],["60","78","p^4"],["736725","2069705","p^4"]],answer
            download(win,"#json","vandiver-native.json");download(win,"#latex","vandiver-native.tex")
            print("Local native service via browser: three independent Vandiver comparison digits and cutoffs matched.",flush=True)
        finally:
            proc.terminate();proc.wait(timeout=10)
    browser.close()
    assert not errors,errors
