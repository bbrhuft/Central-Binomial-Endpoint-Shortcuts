"""Exercise the Modular forms tab offline and via the host-native Workbench."""
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from playwright.sync_api import sync_playwright

package = Path(__file__).resolve().parents[2]
html = next(package.glob("*.html"))
errors = []

def wait_text(page, selector, text):
    page.wait_for_function("([s,t])=>document.querySelector(s).textContent.includes(t)", arg=[selector,text], timeout=30000)

def download(page, selector):
    with page.expect_download() as job:
        page.click(selector)
    return Path(job.value.path()).read_text(encoding="utf-8-sig")

def check_gui(browser,url,native):
    page=browser.new_page(accept_downloads=True,viewport={"width":1280,"height":920})
    page.on("pageerror",lambda e: errors.append(str(e)))
    page.goto(url);page.click("#tabModular");wait_text(page,"#mfRoot","373")
    assert page.locator("#mfDigits li").all_inner_texts()==["3","4","4","2"]
    assert page.locator("#mfProduct math").count()==1
    assert "500" in page.locator("#mfStatus").inner_text()
    page.select_option("#mfIndexMode","primes");page.fill("#mfJump","499");page.click("#mfGo")
    assert page.locator("#mfRows tr.sel td").first.inner_text()=="499"
    prime_csv=download(page,"#mfCSV");assert prime_csv.startswith("p,ap") and "11,-44" in prime_csv
    page.fill("#mfP","11");wait_text(page,"#mfInspectStatus","Nonordinary");assert page.locator("#mfRoot").inner_text()==""
    page.fill("#mfP","2");wait_text(page,"#mfInspectStatus","level prime")
    page.fill("#mfP","503");wait_text(page,"#mfInspectStatus","generated bound")
    page.fill("#mfP","4");wait_text(page,"#mfInspectStatus","Composite")
    page.fill("#mfP","5");wait_text(page,"#mfRoot","373")
    page.select_option("#mfKind","delta");wait_text(page,"#mfInspectStatus","Nonordinary")
    page.fill("#mfP","11");wait_text(page,"#mfInspectStatus","ordinary · polynomial");assert "534612" in page.locator("#mfInspectStatus").inner_text()
    page.select_option("#mfKind","custom");page.locator("#mfFactors input").nth(1).fill("1")
    page.fill("#mfBound","9");page.click("#mfGenerate");wait_text(page,"#mfStatus","through q^9")
    assert page.locator("#mfRows tr td").first.inner_text()=="1/24"
    assert page.locator("#mfApplyAp").is_disabled() and page.locator("#mfIndexMode").is_disabled()
    page.fill("#mfJump","49/24");page.click("#mfGo");assert page.locator("#mfRows tr.sel td").nth(1).inner_text()=="-1"
    if not native:
        page.fill("#mfBound","10001");page.click("#mfGenerate");wait_text(page,"#mfStatus","Standalone HTML generates")
    page.select_option("#mfKind","imported")
    page.locator("#mfFile").set_input_files({"name":"coefficients.csv","mimeType":"text/csv","buffer":b"p,ap\n5,-2\n7,24\n"})
    wait_text(page,"#mfStatus","2 supplied")
    page.locator("#mfIdentify summary").click();page.check("#mfDocumented")
    for key,v in {"mfName":"Level eight","mfLevel":"8","mfWeight":"4","mfD":"1","mfSource":"LMFDB 8.4.a.a"}.items():page.fill("#"+key,v)
    page.fill("#mfP","5");wait_text(page,"#mfRoot","373")
    # Exercise exact supplied integers beyond the generation and 64-bit bounds.
    bigp=str(2**256-2**32-977)
    page.fill("#mfInputPrime",bigp);page.fill("#mfInputAp","17");page.click("#mfSet")
    wait_text(page,"#mfInspectStatus","external primality")
    page.check("#mfAssume");wait_text(page,"#mfInspectStatus","ordinary · polynomial")
    assert len(page.locator("#mfDigits li").all_inner_texts())==4
    page.fill("#mfP","5");wait_text(page,"#mfRoot","373");assert not page.locator("#mfAssume").is_checked()
    quarter=next(package.joinpath("experiments").glob("12-kilbourn*.json"))
    def load_setup(obj):
        page.locator("#setupFile").set_input_files({"name":"setup.json","mimeType":"application/json","buffer":json.dumps(obj).encode()})
        wait_text(page,"#status","Setup loaded")
    cfg=json.loads(quarter.read_text(encoding="utf-8"));cfg["setup"]["primes"]="5,11,503"
    load_setup(cfg);page.click("#tabModular");wait_text(page,"#mfRoot","373")
    page.check("#mfUsePrime");page.click("#mfApplyRoot");assert page.input_value("#right")=="mfroot" and page.input_value("#primes")=="5"
    page.click("#run");wait_text(page,"#status","1 differs");data=json.loads(download(page,"#json"))
    r=data["results"][0];assert (r["compare"]["left"],r["compare"]["right"],r["compare"]["valuation"])==("123","373",3)
    assert r["compare"]["invariants"]["mfroot"]["precision"]==8 and r["compare"]["invariants"]["ap"]["value"]=="-2"
    assert data["setup"]["modularForm"]["kind"]=="kilbourn"
    saved=json.loads(download(page,"#save"));assert saved["setup"]["traces"]["499"]==data["setup"]["traces"]["499"]
    tex=download(page,"#latex");assert "LMFDB8" in tex and "\\alpha_p" in tex and "Hensel" in tex and "eta(" in tex
    sage=download(page,"#sage")
    assert "eta_factors" in sage and "M_hecke" in sage
    # The new assertion block uses Python integer operations. At trivial character
    # its only Sage-specific operation is the Kronecker symbol (1/p)=1.
    arithmetic=sage.split("# Modular-form coefficient and ordinary branch")[1].split("print(")[0]
    arithmetic=arithmetic.replace("from sage.all import kronecker_symbol","")
    exec(arithmetic,{"p":5,"ZZ":int,"kronecker_symbol":lambda d,p:1 if d==1 else None})
    if os.environ.get("WORKBENCH_TEST_OUT"):
        out=Path(os.environ["WORKBENCH_TEST_OUT"]);out.mkdir(parents=True,exist_ok=True)
        (out/("modular-native.tex" if native else "modular-browser.tex")).write_text(tex,encoding="utf-8")
    page.click("#tabModular");wait_text(page,"#mfRoot","373");page.select_option("#mfMode","table")
    page.fill("#mfInputPrime","5");page.fill("#mfInputAp","-2");page.click("#mfSet");wait_text(page,"#mfRoot","373")
    page.fill("#mfTableSource","Verified example");page.click("#mfApplyAp");assert page.input_value("#right")=="ap"
    page.click("#run");wait_text(page,"#status","1 differs")
    r=json.loads(download(page,"#json"));assert r["setup"]["traceName"]=="Verified example" and r["results"][0]["compare"]["right"]=="623"
    load_setup(saved);page.click("#run");wait_text(page,"#status","1 differs")
    # Stale coefficient snapshots must never override the saved generating definition.
    cfg["setup"]["traces"]={"5":"888","503":"1"};load_setup(cfg);page.click("#run");wait_text(page,"#status","2 ineligible")
    rows=json.loads(download(page,"#json"))["results"]
    assert rows[0]["compare"]["right"]=="373" and "nonordinary" in rows[1]["error"] and "generated bound" in rows[2]["error"]
    page.click("#tabModular");wait_text(page,"#mfRoot","373");page.select_option("#mfKind","delta")
    page.fill("#mfBound","10000");page.click("#mfGenerate")
    page.locator("#mfStop").evaluate("btn=>btn.click()");wait_text(page,"#mfStatus","stopped")
    page.select_option("#mfKind","kilbourn");wait_text(page,"#mfRoot","373");page.click("#mfKilbourn");assert page.input_value("#right")=="mfroot"
    if native:
        checked=page.evaluate("""async ()=>{
          const c=modularForms.initial(),rows=modularForms.definition(c).rows;
          async function get(name,v){
            const r=await fetch('/api/modular/'+name,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(v)});
            if(!r.ok)throw Error(await r.text());return r.json();
          }
          for(const [factors,bound] of [[rows,500],[[[1,24]],500],[[[1,1],[5,4]],55],[[[999999,48]],1],[[],5]]){
            const x=await get('eta',{factors,bound}),y=await modularForms.generate(factors,bound);
            if(x.offset24!==y.offset24||String(x.coefficients)!==String(y.coefficients))throw Error('eta parity');
          }
          const tab=modularForms.primeTable(await modularForms.generate(rows,500),500);
          let n=0;
          for(const [s,a] of Object.entries(tab)){
            const p=BigInt(s);if(p===2n||BigInt(a)%p===0n)continue;
            await Promise.all(Array.from({length:8},async(_,i)=>{
              const e=i+1,r=await get('root',{p:s,ap:a,level:'8',weight:4,discriminant:1,exponent:e});
              if(BigInt(r.root)!==modularForms.inspect(p,c,tab,e).root)throw Error('Hecke parity');n++;
            }));
          }
          return n;
        }""")
        assert checked==744
    page.close()

with tempfile.TemporaryDirectory() as tmp,sync_playwright() as pw:
    chrome=os.environ.get("WORKBENCH_TEST_CHROMIUM")
    b=pw.chromium.launch(executable_path=chrome,args=["--no-sandbox"])
    check_gui(b,html.as_uri(),False)
    exe=os.environ.get("WORKBENCH_TEST_BINARY")
    if exe:
        local=Path(tmp)/Path(exe).name
        shutil.copy2(exe,local);shutil.copy2(html,Path(tmp)/html.name)
        proc=subprocess.Popen([str(local),"-no-browser"],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        try:
            for line in proc.stdout:
                found=re.search(r"http://127\.0\.0\.1:\d+",line)
                if found:break
            else:raise RuntimeError("native service failed to start")
            check_gui(b,found.group(),True)
        finally:proc.terminate();proc.wait(timeout=15)
    assert not errors,errors
    print("Modular forms GUI, coefficient browsing, eligibility, cancellation, saved provenance, and comparisons passed."+
          (" Native coefficient arrays and all 744 ordinary prime/precision residues match standalone." if exe else ""))
