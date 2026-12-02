function createModularView({nativeAvailable,apply,download,loadKilbourn,target}){
  const $=id=>document.getElementById(id);
  const el=name=>document.createElement(name);
  // Build native MathML nodes so the offline file needs no font or script server.
  function mathNode(name,...parts){
    const node=document.createElementNS("http://www.w3.org/1998/Math/MathML",name);
    if(name==="mspace")node.setAttribute("width","0.25em");
    for(const part of parts)node.append(typeof part==="object"?part:String(part));
    return node;
  }
  const mi=x=>mathNode("mi",x),mn=x=>mathNode("mn",x),mo=x=>mathNode("mo",x),row=(...x)=>mathNode("mrow",...x);
  const pow=(x,n)=>mathNode("msup",x,n),sub=(x,n)=>mathNode("msub",x,n),frac=(x,y)=>mathNode("mfrac",x,y);
  function paint(id,...parts){$(id).replaceChildren(...(parts.length?[mathNode("math",row(...parts))]:[]));}
  function fraction(n){
    const g=Number(lab.gcd(BigInt(n),24n))||24;
    return {n:n/g,d:24/g};
  }
  function degreeText(n){const f=fraction(n);return f.d===1?String(f.n):f.n+"/"+f.d;}
  function qPower(n){
    if(n===0)return mn(1);
    if(n===24)return mi("q");
    const f=fraction(n);return pow(mi("q"),f.d===1?mn(f.n):frac(mn(f.n),mn(f.d)));
  }
  function nameAt(letter,index){return sub(mi(letter),/^[0-9]+$/.test(String(index))?mn(index):mi(index));}
  const limit=nativeAvailable?modularForms.limits.native:modularForms.limits.browser;
  let series=null,table={},supplied={},page=0,indices=[],primeSet=new Set(),cache=null;
  let job=null,inspection=null,revision=0,activeForm=false,restorePending=false;
  const pageSize=25;
  function status(msg,error=false){$("mfStatus").textContent=msg;$("mfStatus").classList.toggle("error",error);}
  function stop(){job?.abort();job=null;$("mfStop").disabled=true;}
  function formSpec(){
    const kind=$("mfKind").value;
    const c={kind,mode:$("mfMode").value,bound:Number($("mfBound").value),prime:$("mfP").value.trim(),exponent:Number($("mfExp").value)};
    if(kind==="custom"){
      c.factors=[...$("mfFactors").children].map(tr=>[Number(tr.children[0].value),Number(tr.children[1].value)]);
    }
    if(["custom","imported"].includes(kind)&&$("mfDocumented").checked){
      c.eigenform={name:$("mfName").value,level:$("mfLevel").value.trim(),weight:Number($("mfWeight").value),
        discriminant:Number($("mfD").value),source:$("mfSource").value};
    }
    return c;
  }
  function struct(c){return modularForms.definition({...c,prime:"5"});}
  function factorRow(d=1,r=1){
    const tr=el("div");tr.className="mfFactor";
    for(const [label,value,min,max] of [["Eta multiplier",d,1,1000000],["Eta exponent",r,0,48]]){
      const input=el("input");input.type="number";input.min=min;input.max=max;input.value=value;
      input.setAttribute("aria-label",label);input.oninput=()=>edit(true);tr.append(input);
    }
    const del=el("button");del.textContent="Remove";del.onclick=()=>{tr.remove();edit(true);};tr.append(del);$("mfFactors").append(tr);
  }
  function product(rows){
    if(!rows){paint("mfProduct",mi("f"),mo("("),mi("τ"),mo(")"),mo("="),mathNode("munderover",mo("∑"),row(mi("n"),mo("≥"),mn(1)),mo("∞")),nameAt("a","n"),pow(mi("q"),mi("n")));return;}
    const factors=[],eulers=[];
    for(const [d,r] of rows){
      const eta=row(mi("η"),mo("("),...(d===1?[]:[mn(d)]),mi("τ"),mo(")"));
      factors.push(r===1?eta:pow(eta,mn(r)));
      const base=row(mo("("),mn(1),mo("−"),pow(mi("q"),row(...(d===1?[]:[mn(d)]),mi("n"))),mo(")"));
      eulers.push(r===1?base:pow(base,mn(r)));
    }
    paint("mfProduct",mi("f"),mo("("),mi("τ"),mo(")"),mo("="),...(factors.length?factors:[mn(1)]));
    if(!series&&rows.length)paint("mfExpansion",qPower(modularForms.offset24(rows)),mathNode("munderover",mo("∏"),row(mi("n"),mo("="),mn(1)),mo("∞")),...eulers);
  }
  function preview(c){
    paint("mfExpansion");
    let def;
    try{def=struct(c);$("mfIdentityError").textContent="";}
    catch(e){$("mfIdentityError").textContent=e.message;paint("mfProduct");return;}
    product(def.rows);
    const m=def.meta;
    $("mfIdentity").textContent=m?"Level "+m.level+" · weight "+m.weight+" · "+(m.discriminant===1?"trivial character":"quadratic character D = "+m.discriminant)+(m.label?" · LMFDB "+m.label:" · user-supplied identification"):
      (def.rows?"Formal eta product · leading exponent "+degreeText(modularForms.offset24(def.rows))+" · weight "+degreeText(def.rows.reduce((s,[,r])=>s+r*12,0)):"Supplied coefficients · no eigenform identification");
    if(c.mode==="table"){
      paint("mfExpansion");$("mfExpansion").textContent=Object.keys(supplied).length+" supplied coefficient entries";return;
    }
    if(!series)return;
    const terms=[];let count=0,more=false;
    for(let i=0;i<series.coefficients.length;i++){
      const n=BigInt(series.coefficients[i]);if(!n)continue;
      if(count===6){more=true;break;}
      const deg=series.offset24+i*24;
      if(n<0n||count)terms.push(mo(n<0n?"−":"+"));
      const abs=n<0n?-n:n;
      if(deg===0||abs!==1n)terms.push(mn(abs));
      if(deg)terms.push(qPower(deg));
      count++;
    }
    if(!count)terms.push(mn(0));
    if(more)terms.push(mo("+"),mo("⋯"));
    paint("mfExpansion",...terms);
  }
  async function post(path,payload,signal){
    const reply=await fetch("/api/modular/"+path,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(payload),signal});
    if(!reply.ok)throw Error((await reply.text()).trim()||"Native calculation failed");
    return reply.json();
  }
  async function seriesFor(c,signal){
    const {rows}=struct(c);
    if(c.bound>limit)throw Error("Standalone HTML generates through "+limit.toLocaleString("en-US")+". Open the Windows executable for a larger bound.");
    const key=JSON.stringify([rows,c.bound]);
    if(cache?.key===key)return cache.value;
    const value=nativeAvailable?await post("eta",{factors:rows,bound:c.bound},signal):await modularForms.generate(rows,c.bound,signal);
    if(signal?.aborted)throw Error("Generation stopped");
    if(value.offset24!==modularForms.offset24(rows)||value.coefficients.length!==Math.max(0,Math.floor(c.bound-value.offset24/24)+1))
      throw Error("Unexpected eta coefficient count");
    cache={key,value};return value;
  }
  function rebuildIndices(){
    const c=formSpec();page=0;
    if(c.mode==="table"){
      indices=Object.keys(supplied).map(BigInt).sort((a,b)=>a<b?-1:a>b?1:0);
      primeSet=new Set(indices.map(String));
    }else if(series){
      primeSet=new Set(series.offset24%24?[]:modularForms.primeIndices(c.bound).map(String));
      if($("mfIndexMode").value==="primes")indices=[...primeSet].map(Number);
      else if(series.offset24%24)indices=series.coefficients.map((_,i)=>series.offset24+24*i);
      else indices=Array.from({length:c.bound+1},(_,i)=>i);
    }else{indices=[];primeSet=new Set();}
    drawTable();
  }
  function indexValue(i){
    if($("mfMode").value==="table")return [String(i),supplied[i]];
    if(series.offset24%24)return [degreeText(i),String(series.coefficients[(i-series.offset24)/24])];
    const pos=i-series.offset24/24;
    return [String(i),pos<0?"0":String(series.coefficients[pos])];
  }
  function drawTable(){
    const body=$("mfRows"),frag=document.createDocumentFragment(),start=page*pageSize;
    for(const i of indices.slice(start,start+pageSize)){
      const [n,a]=indexValue(i),tr=el("tr");
      for(const value of [n,a]){const td=el("td");td.textContent=value;tr.append(td);}
      const cell=el("td");
      if(primeSet.has(n)){
        const button=el("button");button.textContent="Inspect "+n;
        button.onclick=()=>{if($("mfP").value!==n)$("mfAssume").checked=false;$("mfP").value=n;inspect();$("mfP").focus();};
        cell.append(button);
      }
      tr.append(cell);frag.append(tr);
    }
    body.replaceChildren(frag);
    $("mfPager").textContent=indices.length?(start+1)+"–"+Math.min(start+pageSize,indices.length)+" of "+indices.length:"No coefficients to display";
    $("mfPrev").disabled=page===0;$("mfNext").disabled=start+pageSize>=indices.length;$("mfCSV").disabled=!indices.length;
  }
  async function inspect(){
    inspection?.abort();const ctrl=new AbortController();inspection=ctrl;
    const c=formSpec(),out=$("mfInspectStatus");
    paint("mfRoot");$("mfDigitsBox").hidden=true;$("mfDigits").replaceChildren();
    $("mfApplyAp").disabled=true;$("mfApplyRoot").disabled=true;
    const isHuge=/^\d{1,310}$/.test(c.prime)&&BigInt(c.prime)>=2n**64n;
    $("mfAssumeBox").hidden=!isHuge;
    paint("mfPoly",pow(mi("X"),mn(2)),mo("−"),nameAt("a","p"),mi("X"),mo("+"),mi("ε"),mo("("),mi("p"),mo(")"),pow(mi("p"),row(mi("k"),mo("−"),mn(1))));
    let coefText="";
    try{
      const {meta,rows}=struct(c),available=c.mode==="eta"?series&&!(series.offset24%24):Object.keys(supplied).length;
      if(!meta)paint("mfPoly");
      if(rows&&modularForms.offset24(rows)%24)throw Error("Fractional q-exponents · prime-index coefficients are unavailable.");
      // Attaching a table to a sweep does not require the inspector's prime to be in the table.
      $("mfApplyAp").disabled=!available;$("mfApplyRoot").disabled=!available||!meta;
      if(!/^\d{1,310}$/.test(c.prime))throw Error("Enter a decimal prime");
      const p=BigInt(c.prime);engine.validate(p,$("mfAssume").checked);
      if(!available)throw Error(c.mode==="eta"?"Generate coefficients to inspect this prime.":"Supply coefficients to inspect this prime.");
      const ap=modularForms.coefficient(p,c,table);
      coefText="a"+String.fromCodePoint(0x209a)+" = "+ap+" · ";
      modularForms.levelCheck(meta,p);
      const eps=modularForms.character(meta.discriminant,p);
      const abs=ap<0n?-ap:ap;
      paint("mfPoly",pow(mi("X"),mn(2)),...(ap===0n?[]:[mo(ap<0n?"+":"−"),...(abs===1n?[]:[mn(abs)]),mi("X")]),
        mo(eps===1?"+":"−"),meta.weight===2?mn(p):pow(mn(p),mn(meta.weight-1)),mo("="),mn(0));
      if(ap%p===0n)throw Error("Nonordinary prime · p divides aₚ.");
      out.textContent=coefText+"Lifting the ordinary root…";
      const result=nativeAvailable?await post("root",{p:String(p),ap:String(ap),level:meta.level,weight:meta.weight,discriminant:meta.discriminant,exponent:c.exponent,assume:$("mfAssume").checked},ctrl.signal):
        {root:modularForms.unitRoot(p,ap,meta.weight,eps,c.exponent),eps,precision:c.exponent};
      if(inspection!==ctrl)return;
      const root=BigInt(result.root),M=p**BigInt(c.exponent);
      const det=meta.weight-1>=c.exponent?0n:BigInt(eps)*p**BigInt(meta.weight-1);
      if(result.precision!==c.exponent||result.eps!==eps||root<0n||root>=M||root%p!==engine.mod(ap,p)||engine.mod(root*(root-ap)+det,M)!==0n)
        throw Error("Unit-root verification failed");
      paint("mfRoot",nameAt("α",p),mo("≡"),mn(root),mo("("),mathNode("mtext","mod"),mathNode("mspace"),String(M).length<=12?mn(M):pow(mn(p),mn(c.exponent)),mo(")"));
      out.textContent=coefText+"ordinary · polynomial vanishes modulo "+p+"^"+c.exponent+" · αₚ ≡ aₚ (mod p)";
      for(const [i,d] of lab.digits(root,p,c.exponent,false).entries()){
        const li=el("li");li.textContent=String(d);li.title="Coefficient of p^"+i;$("mfDigits").append(li);
      }
      $("mfDigitsBox").hidden=false;
    }catch(error){if(inspection===ctrl)out.textContent=coefText+error.message;}
  }
  function edit(clear=false){
    revision++;stop();$("mfUseMsg").textContent="";restorePending=false;
    if(clear){series=null;table=$("mfMode").value==="table"?supplied:{};status("");}
    const c=formSpec(),custom=c.kind==="custom",imported=c.kind==="imported";
    $("mfEditFactors").hidden=!custom;$("mfAddFactor").disabled=$("mfFactors").children.length>=modularForms.limits.maxFactors;
    $("mfIdentify").hidden=!(custom||imported);$("mfMetaFields").hidden=!$("mfDocumented").checked;
    $("mfMode").disabled=imported;$("mfGenerateBox").hidden=c.mode!=="eta";$("mfSupply").hidden=c.mode!=="table";
    $("mfIndexMode").disabled=c.mode==="table"||Boolean(series?.offset24%24);
    if($("mfIndexMode").disabled)$("mfIndexMode").value=c.mode==="table"?"primes":"all";
    $("mfKilbourn").hidden=c.kind!=="kilbourn";$("mfIdentity").textContent="";preview(c);rebuildIndices();inspect();
  }
  async function generate(){
    stop();const id=++revision,ctrl=new AbortController();job=ctrl;
    $("mfStop").disabled=false;$("mfGenerate").disabled=true;status("Generating exact coefficients…");
    try{
      const c=formSpec(),result=await seriesFor(c,ctrl.signal);if(id!==revision||ctrl.signal.aborted)return;
      series=result;table=result.offset24%24?{}:modularForms.primeTable(result,c.bound);
      edit(false);status("Computed through q^"+c.bound+" inclusive · "+(nativeAvailable?"native engine":"standalone HTML")+".");
    }catch(e){if(id===revision){status(ctrl.signal.aborted?"Generation stopped.":e.message,!ctrl.signal.aborted);}}
    finally{if(job===ctrl)stop();$("mfGenerate").disabled=Boolean(job);}
  }
  function restore(spec,values,source){
    const c=spec??modularForms.initial();
    $("mfKind").value=c.kind;$("mfMode").value=c.mode;$("mfBound").value=c.bound;
    $("mfP").value=c.prime;$("mfExp").value=c.exponent;$("mfUsePrime").checked=false;$("mfAssume").checked=false;
    $("mfFactors").replaceChildren();for(const [d,r] of (c.factors??[[1,24]]))factorRow(d,r);
    $("mfDocumented").checked=Boolean(c.eigenform);$("mfIdentify").open=Boolean(c.eigenform);
    for(const [id,v] of Object.entries({mfName:c.eigenform?.name??"",mfLevel:c.eigenform?.level??"1",mfWeight:c.eigenform?.weight??4,
      mfD:c.eigenform?.discriminant??1,mfSource:c.eigenform?.source??"",mfTableSource:c.mode==="table"?(source??""):"",mfInputPrime:"",mfInputAp:"",mfJump:""}))$(id).value=v;
    supplied=c.mode==="table"?{...values}:{};$("mfIndexMode").value="all";edit(true);
    restorePending=c.mode==="eta"&&(Boolean(spec)||["kilbourn","delta"].includes(c.kind));
    if(activeForm&&restorePending)open();
  }
  function open(){activeForm=true;$("mfTarget").textContent=target();if(restorePending){restorePending=false;generate();}else inspect();}
  function close(){activeForm=false;}
  for(let i=1;i<=8;i++)$("mfExp").add(new Option(i===1?"p":"p"+"⁰¹²³⁴⁵⁶⁷⁸"[i],String(i)));
  $("mfBound").max=limit;$("mfLimit").textContent=(nativeAvailable?"Native limit":"Standalone limit")+" · B ≤ "+limit.toLocaleString("en-US");
  $("mfKind").onchange=()=>restore(modularForms.initial($("mfKind").value));
  $("mfMode").onchange=()=>{edit(true);if($("mfMode").value==="eta")generate();};
  $("mfAddFactor").onclick=()=>{factorRow();edit(true);};
  for(const id of ["mfBound","mfName","mfLevel","mfD","mfWeight","mfSource","mfDocumented"])$(id).oninput=()=>edit(id==="mfBound");
  $("mfGenerate").onclick=generate;$("mfStop").onclick=()=>{job?.abort();};
  $("mfP").oninput=()=>{$("mfAssume").checked=false;inspect();};$("mfAssume").onchange=inspect;$("mfExp").onchange=inspect;
  $("mfIndexMode").onchange=rebuildIndices;$("mfPrev").onclick=()=>{page--;drawTable();};$("mfNext").onclick=()=>{page++;drawTable();};
  $("mfGo").onclick=()=>{
    try{
      const t=$("mfJump").value.trim();if(!/^\d{1,310}(?:\/\d{1,10})?$/.test(t))throw Error("Enter a nonnegative exponent, such as 37 or 1/24.");
      const [n,d]=t.split("/").map(BigInt),den=d??1n,fractional=$("mfMode").value==="eta"&&Boolean(series?.offset24%24);
      const scale=fractional?24n:1n;if(!den||n*scale%den)throw Error("This exponent is outside the displayed index set.");
      const target=n*scale/den,ix=indices.findIndex(x=>BigInt(x)===target);
      if(ix<0)throw Error("The requested exponent is outside the displayed index set.");
      page=Math.floor(ix/pageSize);drawTable();const tr=$("mfRows").children[ix%pageSize];tr.classList.add("sel");tr.scrollIntoView({block:"nearest"});status("Selected exponent "+t+".");
    }catch(e){status(e.message,true);}
  };
  $("mfCSV").onclick=()=>{
    const primes=$("mfIndexMode").value==="primes";
    download("modular-form-"+(primes?"prime-":"")+"coefficients.csv",[primes?"p,ap":"n,an",...indices.map(i=>indexValue(i).join(","))].join("\r\n"),"text/csv;charset=utf-8");
  };
  $("mfImport").onclick=()=>$("mfFile").click();
  $("mfFile").onchange=async()=>{
    const file=$("mfFile").files[0],id=revision;if(!file)return;
    try{
      if(file.size>3000000)throw Error("Coefficient CSV exceeds 3 MB");
      const entries=lab.traceTable(await file.text());if(id!==revision)return;
      modularForms.validateTable(entries);
      supplied=entries;$("mfTableSource").value=file.name;edit(true);status(Object.keys(entries).length+" supplied coefficients loaded.");
    }catch(e){if(id===revision)status(e.message,true);}finally{$("mfFile").value="";}
  };
  $("mfSet").onclick=()=>{
    try{
      const entry=lab.traceTable("p,ap\n"+$("mfInputPrime").value.trim()+","+$("mfInputAp").value.trim()),p=Object.keys(entry)[0];
      if(BigInt(p)<2n**64n&&!engine.prime(BigInt(p)))throw Error("Enter a prime index");
      if(!Object.hasOwn(supplied,p)&&Object.keys(supplied).length>=25000)throw Error("Coefficient table accepts up to 25,000 rows");
      Object.assign(supplied,entry);const source=$("mfTableSource");
      if(!source.value)source.value="Manual entry";else if(!/manual/i.test(source.value))source.value+=" + manual entry";
      $("mfP").value=p;$("mfAssume").checked=false;edit(true);status("Stored aₚ = "+entry[p]+" at p = "+p+".");
    }catch(e){status(e.message,true);}
  };
  $("mfClear").onclick=()=>{supplied={};$("mfTableSource").value="";edit(true);};
  for(const [id,symbol] of [["mfApplyAp","ap"],["mfApplyRoot","mfroot"]]){
    $(id).onclick=()=>{
      try{
        const c=formSpec();modularForms.definition(c);
        if($("mfUsePrime").checked){
          const p=BigInt(c.prime);engine.validate(p,$("mfAssume").checked);
          modularForms.coefficient(p,c,table);if(symbol==="mfroot")modularForms.inspect(p,c,table,c.exponent);
        }
        apply(c,{...table},c.mode==="table"?$("mfTableSource").value.trim()||"Supplied coefficients":"Exact eta product through q^"+c.bound,
          symbol,$("mfUsePrime").checked,$("mfAssume").checked);
      }catch(e){$("mfUseMsg").textContent=e.message;}
    };
  }
  $("mfKilbourn").onclick=loadKilbourn;
  async function prepareForRun(c,signal){return modularForms.primeTable(await seriesFor(c,signal),c.bound);}
  return {open,close,restore,prepareForRun};
}
