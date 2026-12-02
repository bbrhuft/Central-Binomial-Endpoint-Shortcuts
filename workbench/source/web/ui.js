(function attachUI(engine,experiments){
  const nativeAvailable=globalThis.location?.protocol==="http:"&&
    location.hostname==="127.0.0.1"&&Boolean(document.querySelector('meta[name="workbench-native"][content="2.4"]'));
  const offlineSource="<!doctype html>\n"+document.documentElement.outerHTML
    .replace('<meta name="workbench-native" content="2.4">',"");
  const $=id=>document.getElementById(id);
  function showNativeState(state){
    const badge=$("nativeStatus");
    const labels={standalone:"Standalone HTML",native:"Native backend available",
      disconnected:"Native backend disconnected"};
    badge.dataset.mode=state;
    badge.textContent=labels[state];
    $("nativeHelp").hidden=state==="native";
  }
  showNativeState(nativeAvailable?"native":"standalone");
  const familyLabels={eighth:"Unweighted eighth · C(2k,k)/8ᵏ",quarter:"Unweighted quarter · C(2k,k)/4ᵏ",
    "weighted-eighth":"Linear weighted eighth · (1−2k)C(2k,k)/8ᵏ",
    "power-3":"Weighted cubes", "power-5":"Weighted fifth powers",
    "power-6":"Weighted sixth powers","power-7":"Weighted seventh powers",hyper:"Hypergeometric series"};
  const cutoffLabels={custom:"User-defined cutoff",half:"Half · (p−1)/2","half-3":"Half − 3","half+3":"Half + 3",
    quarter:"Lower quarter · (p−1)/4","three-quarters":"Three-quarters · 3(p−1)/4",
    "two-thirds":"Two-thirds · 2(p−1)/3",full:"Full · p−1","full-3":"Full − 3 · p−4"};
  const modes={pair:"Sum and last term",sum:"Sum only",mixed:"Mixed precision at Half"};
  const choices=(el,items,value)=>{
    el.replaceChildren(...items.map(([v,label])=>new Option(label,v)));
    if(items.some(([v])=>String(v)===String(value)))el.value=String(value);
  };
  const cell=(tr,str,cls)=>{
    const td=document.createElement("td");td.textContent=str;if(cls)td.className=cls;tr.append(td);return td;
  };
  function formula(f){
    if(f==="hyper")return "Truncated hypergeometric series with polynomial weight";
    const r=engine.rank(f);
    if(r)return "[(2k+1)^"+r+" − (2k)^"+r+"] · (C(2k,k)/4ᵏ)^"+r;
    return f==="quarter"?"C(2k,k)/4ᵏ":f==="eighth"?"C(2k,k)/8ᵏ":"(1−2k)C(2k,k)/8ᵏ";
  }
  function routePanel(id,index){
    const box=$(id);
    box.innerHTML='<div class="fields"><label class="wide">Summand<select data-field="family"></select></label>'
      +'<label class="wide">Inclusive cutoff<select data-field="cut"></select></label>'
      +'<label>Output<select data-field="mode"></select></label><label>Exponent e in pᵉ<select data-field="exponent"></select></label>'
      +'<div class="wide fields" data-series hidden>'
      +'<label>Upper parameters α<input data-field="alpha" class="mono" maxlength="1024"></label>'
      +'<label>Lower parameters β<input data-field="beta" class="mono" maxlength="1024"></label>'
      +'<label>Argument z<input data-field="z" class="mono" maxlength="121"></label>'
      +'<label>Cutoff m or fraction of p−1<input data-field="cutoff" class="mono" maxlength="121"></label>'
      +'<label class="wide">Polynomial coefficients, constant first<input data-field="weight" class="mono" maxlength="1024"></label>'
      +'</div>'
      +'<label class="wide" data-euler hidden>Euler residue E<sub>p−3</sub> mod p<input data-field="seed" placeholder="Integer or p:residue entries"></label></div>'
      +'<div class="routeInfo"><div class="formula"></div><div class="routeNote"></div></div>';
    if(index==="A"){
      const checks=document.createElement("div");
      checks.className="checks";checks.id="slowBox";checks.hidden=true;
      checks.innerHTML='<label><input id="slow" type="checkbox">Compute missing Euler residues in the browser (p ≤ 10⁷)</label>';
      box.append(checks);
    }
    const field=key=>box.querySelector('[data-field="'+key+'"]');
    const F=field("family"),C=field("cut"),M=field("mode"),E=field("exponent"),seed=field("seed");
    choices(F,Object.entries(familyLabels));
    const seriesKeys=Object.keys(lab.defaults);
    const setSeries=spec=>{for(const key of seriesKeys)field(key).value=spec[key];};
    setSeries(lab.defaults);
    function update(state={}){
      if(state.family&&Object.hasOwn(engine.routes,state.family))F.value=state.family;
      const f=F.value;
      const general=f==="hyper";
      box.querySelector("[data-series]").hidden=!general;
      if(state.series)setSeries(state.series);
      choices(C,Object.keys(engine.routes[f]).map(k=>[k,cutoffLabels[k]??k]),state.cut??C.value);
      choices(M,Object.entries(modes).filter(([mode])=>general?mode==="pair":mode!=="mixed"||(C.value==="half"&&f!=="eighth")),state.mode??M.value);
      choices(E,Array.from({length:engine.max(f,C.value,M.value)},(_,i)=>[i+1,String(i+1)]),
        state.exponent??(Number(E.value)||Math.min(3,engine.max(f,C.value,M.value))));
      if(Object.hasOwn(state,"seed"))seed.value=state.seed??"";
      box.querySelector(".formula").textContent=formula(f);
      const c=C.value, exp=Number(E.value), needs=c==="quarter"&&exp===3;
      const note=[general?"Odd prime, p-integral terms":c==="quarter"||c==="three-quarters"?"p ≡ 1 mod 4":c==="two-thirds"?"p ≡ 1 mod 6":
        f==="eighth"?"Odd prime, valid cutoff":"p ≥ 5, valid cutoff"];
      note.push(M.value==="mixed"?"Sum p^"+exp+", last term p^"+Math.min(exp,3):"Modulo p^"+exp);
      if(general)note.push(nativeAvailable?"BGS block products · split at isolated singular steps":"O(m) direct recurrence · m ≤ 10,000");
      else if(needs)note.push("O(log p) shortcut with supplied Euler residue");
      else note.push(["quarter","three-quarters","two-thirds"].includes(c)?"Expected O(log p) modular work":"O(log p) modular work");
      const single=$("primes").value.trim();
      if(/^\d{1,310}$/.test(single)){
        try{
          const p=BigInt(single);
          note.push("m = "+(general?lab.parameters(get().series).cutoff(p):engine.cutoff(p,f,c)));
        }catch(e){note.push(e.message);}
      }
      box.querySelector(".routeNote").textContent=note.join(" · ");
      box.querySelector("[data-euler]").hidden=!needs;
      updateSlow();
    }
    function get(){
      const route={family:F.value,cut:C.value,mode:M.value,exponent:Number(E.value)};
      if(F.value==="hyper")route.series=Object.fromEntries(seriesKeys.map(key=>[key,field(key).value]));
      return route;
    }
    for(const key of seriesKeys)field(key).addEventListener("change",()=>update());
    function requiresEuler(){return !box.querySelector("[data-euler]").hidden;}
    F.addEventListener("change",()=>{const f=F.value;update({cut:Object.keys(engine.routes[f])[0],exponent:2,seed:""});});
    C.addEventListener("change",()=>update({exponent:Math.min(2,engine.max(F.value,C.value,"pair"))}));
    M.addEventListener("change",()=>update({exponent:engine.max(F.value,C.value,M.value)}));
    E.addEventListener("change",()=>update());
    return {get,update,requiresEuler,seed};
  }
  let a,b;
  function updateSlow(){
    if(a&&b)$("slowBox").hidden=!(a.requiresEuler()||($("compareType").value==="query"&&b.requiresEuler()));
  }
  a=routePanel("routeA","A");b=routePanel("routeB","B");
  for(const id of ["shiftA","shiftB"])choices($(id),Array.from({length:8},(_,i)=>[i,i+""]));
  choices($("researchPick"),[["","Custom endpoint evaluation"],...research.cases.map(item=>[item.id,item.title])],"");
  const jsonify=x=>JSON.stringify(x,(_,v)=>typeof v==="bigint"?String(v):v,2);
  let rows=[],selected=-1,active=null,lastConfig=null, view="work",traces=null,traceName="",attachedForm=null,
    lastFit=null,runManifest=null,fitTask=null;
  let selectedColumns=[],setupMeta={},loadedFormula="",basisTaskSequence=0,cachedTraining=null;
  let analysisSnapshot=null;
  function fitSettings(){
    return {basis:$("fitBasis").value.split(/\r?\n/).map(x=>x.trim()).filter(Boolean),
      power:Number($("fitPower").value),height:Number($("fitHeight").value)};
  }
  function valuesIn(id){
    return [...$(id).querySelectorAll('input:checked')].map(e=>e.value);
  }
  function builderSettings(){
    return {atoms:valuesIn("builderAtoms"),signs:valuesIn("builderSigns"),weight:Number($("builderWeight").value),constant:$("builderConstant").checked,custom:$("builderCustom").value};
  }
  function savedAnalysis(){
    return {...fitSettings(),columns:[...selectedColumns],classMod:Number($("classMod").value),
      threshold:Number($("extraVal").value),residue:$("chanceClass").value==="all"?"all":Number($("chanceClass").value),
      digits:$("digits").value,hideSkipped:$("hideSkipped").checked,builder:builderSettings()};
  }
  function checkbox(parent,value,label){
    const wrapper=document.createElement("label"),input=document.createElement("input");
    input.type="checkbox";input.value=value;wrapper.append(input,document.createTextNode(label));$(parent).append(wrapper);return input;
  }
  for(const [name,weight] of workspace.atoms)checkbox("builderAtoms",name,name+" ("+weight+")");
  for(const name of workspace.signs)checkbox("builderSigns",name,name);
  function generateChoices(){
    const basis=fitSettings().basis;
    $("builderCandidates").replaceChildren();
    let items;
    try{items=workspace.products(builderSettings());}
    catch(error){$("builderInfo").textContent=error.message;return;}
    for(const text of items)checkbox("builderCandidates",text,text).checked=basis.includes(text);
    $("builderInfo").textContent=items.length+" candidate product"+(items.length===1?"":"s");
  }
  for(const id of ["builderAtoms","builderSigns","builderWeight","builderConstant","builderCustom"])$(id).onchange=generateChoices;
  function invalidateFit(){
    basisTaskSequence++;cachedTraining=null;$("fitAnyway").hidden=true;if(fitTask)fitTask.cancelled=true;
    lastFit=null;$("fitExport").disabled=true;$("basisNotice").hidden=true;
    $("fitResult").textContent="Check the training columns or find relations for this basis.";
  }
  $("builderUse").onclick=()=>{
    const chosen=valuesIn("builderCandidates");
    if(!chosen.length||chosen.length>8){$("builderInfo").textContent="Choose between one and eight products. Currently selected: "+chosen.length+".";return;}
    $("fitBasis").value=chosen.join("\n");invalidateFit();$("builderInfo").textContent=chosen.length+" expressions copied into the editable basis.";
  };
  for(const id of ["fitBasis","fitHeight","fitPower"])$(id).oninput=invalidateFit;
  function classOptions(chosen="all"){
    const mod=Number($("classMod").value);
    choices($("chanceClass"),[["all","All tested classes"],...Array.from({length:mod},(_,i)=>[String(i),i+" mod "+mod])],chosen);
  }
  function applyAnalysis(c){
    const s=workspace.settings(c);
    $("fitBasis").value=s.basis.join("\n");$("fitPower").value=s.power;$("fitHeight").value=s.height;
    $("classMod").value=s.classMod;$("extraVal").value=s.threshold;classOptions(String(s.residue));
    $("digits").value=s.digits;$("hideSkipped").checked=s.hideSkipped;
    $("resultsTable").classList.toggle("hide-skipped",s.hideSkipped);
    for(const [key,id] of [["atoms","builderAtoms"],["signs","builderSigns"]])
      for(const el of $(id).querySelectorAll("input"))el.checked=s.builder[key].includes(el.value);
    $("builderCustom").value=s.builder.custom;$("builderWeight").value=s.builder.weight;$("builderConstant").checked=s.builder.constant;generateChoices();
    selectedColumns=s.columns.slice();drawHeaders(c);
  }
  function drawHeaders(c){
    const header=$("resultHeaders"),chips=$("columnList");
    header.replaceChildren();chips.replaceChildren();
    for(const name of ["Prime p","Status","Result",...selectedColumns.map(k=>workspace.label(k,c)),"ms"]){
      const th=document.createElement("th");th.scope="col";th.textContent=name;header.append(th);
    }
    for(const k of selectedColumns){
      const name=workspace.label(k,c),chip=document.createElement("span"),remove=document.createElement("button");
      chip.className="columnChip";chip.append(document.createTextNode(name));remove.textContent="×";
      remove.title="Remove "+name;remove.setAttribute("aria-label",remove.title);
      remove.onclick=()=>{selectedColumns=selectedColumns.filter(v=>v!==k);redrawTable();};
      chip.append(remove);chips.append(chip);
    }
  }
  function redrawTable(){
    const input=lastConfig??{a:a.get(),left:$("left").value,type:$("compareType").value,shiftA:Number($("shiftA").value),research:$("researchPick").value};
    drawHeaders(input);
    const frag=document.createDocumentFragment();
    rows.forEach((r,i)=>frag.append(tableRow(r,i)));
    $("rows").replaceChildren(frag);
    if(selected>=0)inspect(selected);
  }
  choices($("columnPower"),Array.from({length:8},(_,i)=>[i,String(i)]),3);
  $("columnKind").onchange=()=>{$("columnPowerLabel").hidden=workspace.basic.includes($("columnKind").value);};
  $("columnAdd").onclick=()=>{
    const kind=$("columnKind").value,k=workspace.basic.includes(kind)?kind:kind+":"+$("columnPower").value;
    if(!selectedColumns.includes(k)){selectedColumns.push(k);redrawTable();}
  };
  function exportConfig(){
    return {...lastConfig,analysis:savedAnalysis()};
  }
  function clearRun(){
    rows=[];lastConfig=null;runManifest=null;analysisSnapshot=null;
    clearDetail();$("rows").replaceChildren();$("researchAggregate").hidden=true;
    invalidateFit();
    for(const id of ["json","csv","latex","checkBasis","fit"])$(id).disabled=true;
  }

  const modularView=createModularView({nativeAvailable,download,
    target(){
      const primes=$("primes").value.trim();
      return $("researchPick").value?"The current preset has a fixed comparison. Choose a custom evaluation or open Kilbourn’s experiment.":
        "Current Workbench input · "+(primes.length>60?primes.slice(0,57)+"…":primes)+" · evaluation A at p^"+a.get().exponent+".";
    },
    loadKilbourn(){
      const preset=studyPresets.find(x=>x.id==="12-kilbourn-unit-root-next-digit-p4");
      loadConfig({...preset.config,title:preset.title,detail:preset.detail},preset.provenance);
    },
    apply(spec,values,source,symbol,single,assume){
      if(active||fitTask)throw Error("Stop the active calculation before attaching a form.");
      if($("researchPick").value)throw Error("Choose a custom comparison or open Kilbourn’s experiment below.");
      const A=a.get();
      if(single&&spec.exponent>engine.max(A.family,A.cut,A.mode))throw Error("Evaluation A supports at most p^"+engine.max(A.family,A.cut,A.mode)+" for this endpoint. Choose a lower inspector precision or change evaluation A.");
      const attached=JSON.parse(JSON.stringify(spec));
      if(single){
        $("primes").value=spec.prime;$("assume").checked=assume;$("filter").value="";
        a.update({...A,exponent:spec.exponent});
      }
      const priorRight=$("right").value.trim();
      clearRun();attachedForm=attached;traces=values;traceName=source;
      if(setupMeta.title&&priorRight!==symbol){
        setupMeta={...setupMeta,title:"Custom comparison with "+(symbol==="mfroot"?"the ordinary unit root":"aₚ"),detail:""};
        $("runTitle").textContent=setupMeta.title;$("presetDetail").hidden=true;
      }
      if($("compareType").value==="none")$("compareType").value="expr";
      $("right").value=symbol;$("shiftB").value="0";showTraces();modeUI();tab("work");
      status("Attached "+modularForms.definition(spec).name+" to the right-hand expression. Run the comparison.");
    }
  });
  function showTraces(){
    $("traceClear").disabled=!traces&&!attachedForm;
    if(attachedForm){$("traceInfo").textContent=modularForms.definition(attachedForm).name+" · "+(attachedForm.mode==="eta"?"exact eta coefficients through q^"+attachedForm.bound:traceName||"supplied coefficients")+" · ap available"+(modularForms.definition(attachedForm).meta?" · mfroot at ordinary good primes":"");return;}
    $("traceInfo").textContent=traces?Object.keys(traces).length+" coefficients loaded"+(traceName?" from "+traceName:""):
      "CSV columns p and ap make ap available in expressions.";
  }
  $("traceLoad").onclick=()=>$("traceFile").click();
  $("traceClear").onclick=()=>{if(active||fitTask)return;traces=null;traceName="";attachedForm=null;modularView.restore(null);showTraces();};
  $("traceFile").onchange=async()=>{
    const file=$("traceFile").files[0];if(!file)return;
    try{
      if(file.size>3000000)throw Error("Trace CSV exceeds 3 MB");
      const values=lab.traceTable(await file.text());if(active||fitTask)throw Error("Wait for the current calculation to finish.");traces=values;traceName=file.name;attachedForm=null;modularView.restore(null);showTraces();
    }catch(e){status(e.message,true);}finally{$("traceFile").value="";}
  };
  function tab(name){
    view=name;
    for(const [panel,button] of [["work","tabWork"],["examples","tabExamples"],["modular","tabModular"],["analysis","tabAnalysis"],["guide","tabGuide"]]){
      $(panel).hidden=panel!==name;$(button).setAttribute("aria-current",String(panel===name));
    }
    if(name==="modular")modularView.open();else modularView.close();
  }
  $("tabModular").onclick=$("editForm").onclick=()=>tab("modular");
  $("tabWork").onclick=()=>tab("work");$("tabExamples").onclick=()=>tab("examples");$("tabAnalysis").onclick=()=>{tab("analysis");refreshAnalysis();};$("tabGuide").onclick=()=>tab("guide");
  function modeUI(){
    const val=$("compareType").value;
    $("routeB").hidden=val!=="query";$("compareFields").hidden=val==="none";
    updateSlow();
  }
  $("compareType").onchange=()=>{
    if($("compareType").value==="query"||$("compareType").value==="direct")$("right").value="S2";
    if($("compareType").value==="expr")$("right").value="0";
    modeUI();
  };
  $("primes").oninput=()=>{a.update();b.update();};
  function validSetup(c){
    experiments.validateQuerySetup(c);
    if(c.research){
      if(!Object.hasOwn(research.byId,c.research))throw Error("Unknown research experiment");
      if(c.research==="euler-windows"&&(!Number.isInteger(c.threshold)||c.threshold<0||c.threshold>10000000))
        throw Error("K must be an integer from 0 to 10,000,000");
    }
    return c;
  }
  function researchUI(){
    const id=$("researchPick").value;
    const item=id?research.byId[id]:null;
    $("researchControls").hidden=!item;
    $("evaluationPanel").hidden=Boolean(item);
    $("comparisonPanel").hidden=Boolean(item);
    $("thresholdBox").hidden=id!=="euler-windows";
    $("quarterControls").hidden=id!=="quarter-fourth";
    if(item){
      $("researchQuestion").textContent=item.question;
      $("researchDescription").textContent=item.detail;
      const browserLimit=item.limit.toLocaleString("en-IE"),nativeLimit=research.nativeLimits[id].toLocaleString("en-IE");
      $("researchCost").textContent="Prime limits · Standalone HTML p ≤ "+browserLimit+" · Native backend p ≤ "+nativeLimit+" · "+item.citation;
    }
  }
  $("researchPick").onchange=()=>{
    if(active||fitTask){$("researchPick").value=lastConfig?.research??"";return;}
    clearRun();setupMeta={};loadedFormula="";if(attachedForm){attachedForm=null;traces=null;traceName="";modularView.restore(null);showTraces();}researchUI();
    const item=research.byId[$("researchPick").value];
    $("runTitle").textContent=item?.title??"Results";
    $("presetDetail").hidden=true;
    if(item)$("filter").value=item.filter??"";
    applyAnalysis({...config(),analysis:undefined});status("Ready to evaluate.");
  };
  function loadConfig(c,meta){
    if(active||fitTask){status("Stop the running calculation before opening a setup.",true);return false;}
    c={type:c.direct?"direct":c.b?"query":c.left?"expr":"none",shiftA:0,shiftB:0,...c};
    validSetup(c);workspace.settings(c);
    const provenance=meta??c.provenance;
    setupMeta={...(c.title?{title:String(c.title)}:{}),...(c.detail?{detail:String(c.detail)}:{}),
      ...(provenance&&typeof provenance==="object"?{provenance}: {})};
    clearRun();
    $("primes").value=c.primes;$("filter").value=c.filter??"";$("assume").checked=Boolean(c.assume);
    $("compareType").value=c.type;
    $("researchPick").value=c.research??"";
    $("threshold").value=c.threshold??10;
    $("quarterFull").checked=c.quarterFull===true;
    $("spot").checked=Boolean(c.spot);
    attachedForm=c.modularForm??null;traces=c.traces??null;traceName=typeof c.traceName==="string"?c.traceName:"";modularView.close();modularView.restore(attachedForm,traces,traceName);showTraces();
    researchUI();
    a.update({...c.a,seed:c.eulerA});b.update({...c.b,seed:c.eulerB});
    $("left").value=c.left??"S";$("right").value=c.right??"0";
    $("shiftA").value=c.shiftA;$("shiftB").value=c.shiftB;$("slow").checked=Boolean(c.slow);
    modeUI();tab("work");
    $("runTitle").textContent=c.title??"Results";
    $("presetDetail").textContent=c.detail??"";$("presetDetail").hidden=!c.detail;
    loadedFormula=formulaSignature(c);applyAnalysis(c);status("Ready to evaluate.");return true;
  }
  function formulaSignature(c){
    const track=t=>t?[t.family,t.cut,t.mode,t.exponent,...(t.family==="hyper"?Object.keys(lab.defaults).map(k=>String(t.series[k]).replace(/\s/g,"")):[])]:null;
    return JSON.stringify([c.research??"",c.type,track(c.a),c.type==="query"?track(c.b):null,
      c.type==="none"?"":(c.left??"S").replace(/\s/g,""),c.type==="none"?"":(c.right??"0").replace(/\s/g,""),c.shiftA,c.shiftB,c.modularForm?[c.modularForm.kind,c.modularForm.mode,c.modularForm.factors,c.modularForm.eigenform,c.modularForm.mode==="table"?c.traces:null]:null]);
  }
  function config(){
    const id=$("researchPick").value;
    const type=id?"none":$("compareType").value;
    const extra=id?{research:id,threshold:Number($("threshold").value),title:research.byId[id].title}:{};
    if(id==="quarter-fourth")extra.quarterFull=$("quarterFull").checked;
    const current=validSetup({primes:$("primes").value,filter:$("filter").value,assume:$("assume").checked,
      type,a:a.get(),b:type==="query"?b.get():null,direct:type==="direct",
      left:$("left").value,right:$("right").value,shiftA:Number($("shiftA").value),
      shiftB:Number($("shiftB").value),slow:!$("slowBox").hidden&&$("slow").checked,
      eulerA:a.requiresEuler()?a.seed.value:"",eulerB:type==="query"&&b.requiresEuler()?b.seed.value:"",
      spot:$("spot").checked,traces,traceName,...(attachedForm?{modularForm:attachedForm}:{}),...setupMeta,...extra,analysis:savedAnalysis()});
    if(current.provenance&&loadedFormula&&loadedFormula!==formulaSignature(current))
      current.provenance={...current.provenance,adapted:true};
    return current;
  }
  function status(message,error=false){
    $("status").textContent=message;$("status").classList.toggle("error",error);
  }
  function hiddenRow(row){
    return $("hideSkipped").checked&&["Filtered","Ineligible"].includes(row.status);
  }
  $("hideSkipped").onchange=()=>{
    $("resultsTable").classList.toggle("hide-skipped",$("hideSkipped").checked);
    if(selected<0||hiddenRow(rows[selected])){
      const next=rows.findIndex(row=>!hiddenRow(row));
      if(next>=0)inspect(next);
      else clearDetail();
    }
  };
  function clearDetail(){
    const old=$("rows").children[selected];
    if(old)old.removeAttribute("aria-selected");
    selected=-1;
    $("detail").textContent="Select a result to inspect it.";
    $("digitPanel").hidden=true;
    for(const id of ["copy","sage"])$(id).disabled=true;
  }
  function auditCheck(row){
    if(!row.a)return null;
    const q=row.a,limit=q.family==="hyper"?200n:2000n;
    if(q.m>limit)return null;
    try{
      const ref=experiments.reference(row.p,q);
      const sumMatches=ref.sum===q.sum;
      const lastMatches=q.last===null?null:ref.last%(row.p**BigInt(q.lastExponent))===q.last;
      return {method:q.family==="hyper"?"Exact rational terms":"Exact binomial terms",
        sumMatches,lastMatches,passed:sumMatches&&lastMatches!==false};
    }catch(error){
      return {error:error.message,passed:false};
    }
  }
  function renderDigits(row,comp,balanced){
    const digits=comp?lab.digits(comp.difference,row.p,comp.precision,balanced):[];
    $("digitGrid").replaceChildren(...digits.map((digit,i)=>{
      const li=document.createElement("li");
      li.textContent="Digit "+(i+1)+" · "+digit;
      if(i+1===comp.firstDifferingDigit){
        li.className="hit";
        li.textContent+=" · first difference";
      }
      return li;
    }));
    $("digitPanel").hidden=digits.length===0||$("digits").value==="decimal";
  }
  function refreshAnalysis(){
    const modulus=Number($("classMod").value),raw=Number($("extraVal").value);
    const extra=Number.isInteger(raw)&&raw>=1&&raw<=8?raw:3;
    const groups=discovery.stratify(rows,modulus,extra);
    $("strata").replaceChildren(...groups.map(g=>{
      const tr=document.createElement("tr");
      for(const value of [g.r+" mod "+modulus,g.rows,(g.exact?"":"≥")+g.minimum,g.agree,g.extra+" / "+g.tested])cell(tr,String(value));
      return tr;
    }));
    $("analysisMeta").textContent=groups.length?
      groups.reduce((s,g)=>s+g.rows,0)+" comparisons with measured digits. ≥ indicates a lower bound.":
      "Run a comparison to populate this table.";
    $("fit").disabled=!groups.length||Boolean(active)||Boolean(fitTask);
    $("fitStop").disabled=!fitTask;
    $("checkBasis").disabled=$("fit").disabled;
    const residue=$("chanceClass").value==="all"?"all":Number($("chanceClass").value);
    const sample=chance.sample(rows,extra,modulus,residue,runManifest,lastConfig);
    const m=sample.model;$("chanceNumbers").textContent=analysisView.modelText(m,extra);
    $("chanceDetails").textContent=rows.length?"Below entry valuation: "+m.below+" · insufficient precision: "+m.tooShort+" · no usable comparison: "+m.noComparison+
      (m.hits.length?" · reaching threshold: "+m.hits.slice(0,12).join(", ")+(m.hits.length>12?" …":""):""):"";
    analysisSnapshot={modulus,extra,groups,residue,chance:m,points:sample.points};
    if(view==="analysis")analysisView.plot($("valuationPlot"),$("plotCaption"),sample.points);
    return {modulus,extra,groups,residue,chance:m};
  }
  $("classMod").onchange=()=>{classOptions();refreshAnalysis();};
  $("chanceClass").onchange=refreshAnalysis;
  if(typeof ResizeObserver!=="undefined")new ResizeObserver(()=>{
    if(view==="analysis"&&analysisSnapshot)analysisView.plot($("valuationPlot"),$("plotCaption"),analysisSnapshot.points);
  }).observe($("plotBox"));
  $("extraVal").onchange=refreshAnalysis;
  function fitText(fit){
    const {basis,power,height}=fit.settings;
    const lines=["Target (Left − Right)/p^"+power+" mod p",
      fit.training.length+" training primes · "+fit.holdout.length+" holdout primes",
      fit.noDigit+" rows without a comparable digit · "+fit.unavailableCount+" rows with unavailable basis features",
      fit.algorithm+" · "+fit.latticePrimes+" primes used to build the lattice",
      (fit.complete?"":"At least ")+fit.trainMatches+" training matches · "+(fit.complete?"":"at least ")+fit.allMatches+" also verified on holdout"];
    if(fit.liftWarning)lines.push(fit.liftWarning);
    function formatted(candidate){
      const params=candidate.numerators.map((n,i)=>n?"("+n+")*("+basis[i]+")":"").filter(Boolean);
      return "("+ (params.join(" + ")||"0") +") / "+candidate.denominator;
    }
    for(const candidate of fit.candidates)lines.push(formatted(candidate));
    if(fit.allMatches>fit.candidates.length)lines.push("Showing "+fit.candidates.length+" verified candidates");
    if(!fit.complete)lines.push("Search budget reached. The list of checked candidates may be incomplete.");
    else if(!fit.allMatches)lines.push("No holdout-verified relation at height "+height);
    for(const candidate of fit.trainingOnly)lines.push("Training only · "+formatted(candidate)+" · holdout "+candidate.verified+"/"+fit.holdout.length);
    return lines.join("\n");
  }
  function columnReport(prepared){
    const notice=$("basisNotice"),pairs=prepared.collisions;
    notice.hidden=false;notice.classList.toggle("coincidence",pairs.length>0);
    notice.textContent=pairs.length?"Indistinguishable on all "+prepared.train.length+" training primes: "+
      pairs.map(([a,b])=>a+" = "+b).join(" · ")+". Add primes in another eligible class or change the basis.":
      "All columns are pairwise distinguishable on the "+prepared.train.length+" training primes.";
  }
  async function fitOrCheck(checkOnly,acknowledged=false){
    if(fitTask||active)return;
    const task={cancelled:false},sequence=++basisTaskSequence;
    fitTask=task;lastFit=null;refreshAnalysis();$("fitExport").disabled=true;$("basisNotice").hidden=true;
    $("fitResult").textContent="Checking features on usable training primes…";
    await new Promise(resolve=>setTimeout(resolve,0));
    try{
      const settings=fitSettings();
      const prepared=cachedTraining??await discovery.prepare(rows,lastConfig,settings,task);
      if(task.cancelled||sequence!==basisTaskSequence)return;
      cachedTraining=prepared;columnReport(prepared);
      if(checkOnly){$("fitResult").textContent=prepared.train.length+" training primes · "+prepared.holdout.length+" reserved for holdout.";return;}
      if(prepared.collisions.length&&!acknowledged){
        $("fitResult").textContent="Two or more features have the same training column. You can still fit this basis.";
        $("fitAnyway").hidden=false;return;
      }
      $("fitResult").textContent="Building the modular lattice and checking candidates…";
      await new Promise(resolve=>setTimeout(resolve,0));
      const fit=await discovery.fit(rows,lastConfig,settings,task,prepared);
      if(task.cancelled||sequence!==basisTaskSequence)return;
      lastFit=fit;$("fitResult").textContent=fitText(fit);$("fitExport").disabled=false;
    }catch(error){if(sequence===basisTaskSequence)$("fitResult").textContent=error.message;}
    finally{fitTask=null;refreshAnalysis();}
  }
  $("fit").onclick=()=>{ $("fitAnyway").hidden=true;fitOrCheck(false); };
  $("checkBasis").onclick=()=>{ $("fitAnyway").hidden=true;fitOrCheck(true); };
  $("fitAnyway").onclick=()=>{ $("fitAnyway").hidden=true;fitOrCheck(false,true); };
  $("fitStop").onclick=()=>{if(fitTask)fitTask.cancelled=true;};
  $("fitExport").onclick=()=>download("endpoint-fit.json",jsonify({version:audit.version,setup:exportConfig(),fit:lastFit}),"application/json");
  async function fetchNative(mode,primes,spec,full,signal){
    if(!primes.length)return new Map();
    let reply;
    try{
      reply=await fetch("/api/evaluate",{method:"POST",
        headers:{"Content-Type":"application/json"},
        body:JSON.stringify({mode,primes:primes.map(Number),full,series:spec}),signal});
    }catch(error){
      if(signal.aborted)throw error;
      showNativeState("disconnected");
      throw Error("Native backend connection lost. Restart Central-Binomial-Workbench.exe and use the new local tab it opens.");
    }
    showNativeState("native");
    if(!reply.ok)throw Error("Native backend: "+(await reply.text()).trim());
    const data=await reply.json();
    if(data.length!==primes.length||data.some((row,j)=>row.p!==Number(primes[j])))
      throw Error("Native backend returned an unexpected batch");
    return new Map(data.map(row=>[BigInt(row.p),row]));
  }
  async function nativeBatch(primes,setup,task){
    const filter=BigInt(setup.filter||1);
    const eligible=primes.filter(p=>p>=3n&&(filter===1n||p%filter===1n)&&
      p<=lab.nativePrimeLimit&&engine.prime(p));
    const signal=task.controller.signal;
    if(setup.research){
      const mode=setup.research, item=research.byId[mode];
      const candidates=eligible.filter(p=>p>=5n&&p<=research.nativeLimits[mode]&&(!item.requiresOneModFour||p%4n===1n));
      return {research:await fetchNative(mode,candidates,undefined,setup.quarterFull,signal)};
    }
    const result={};
    for(const [key,track] of [["a",setup.a],["b",setup.b]]){
      if(track?.family!=="hyper")continue;
      result[key]=await fetchNative("series",eligible,{...track.series,digits:track.exponent},false,signal);
    }
    return result;
  }

  function summary(r){
    if(r.compare){
      const c=r.compare;return c.firstDifferingDigit===null?"mod p^"+c.precision:"Digit "+c.firstDifferingDigit+" of "+c.precision;
    }
    if(r.note)return r.note;
    if(r.error)return r.error;
    if(r.a)return "Sum mod p^"+r.a.sumExponent+(r.a.last===null?"":" · Last mod p^"+r.a.lastExponent);
    return "—";
  }
  function inspect(i){
    const r=rows[i];if(!r)return;
    const t=$("rows").children;if(t[selected])t[selected].removeAttribute("aria-selected");
    selected=i;t[i].setAttribute("aria-selected","true");
    const q=["p = "+r.p,r.status+" · "+summary(r)];
    if(r.primality)q.push(r.primality);
    if(r.milliseconds!==undefined){
      const basis=timing.description(r);
      q.push("Evaluation time = "+timing.format(r)+" ms"+(basis?" · "+basis:""));
    }
    const digitMode=$("digits").value, balanced=digitMode==="balanced";
    const comp=discovery.rowComparison(r);
    function add(label,value,exponent){
      if(value===null)return;
      q.push(label+" mod p^"+exponent+" = "+value);
      if(digitMode!=="decimal")q.push("  "+(balanced?"balanced ":"")+"base-p digits, units first ["+
        lab.digits(value,r.p,exponent,balanced).join(", ")+"]");
    }
    for(const [label,x] of [["A",r.a],["B",r.b]])if(x){
      q.push("",label+" · "+formula(x.family)+" · m = "+x.m,x.method);
      if(typeof x.euler==="bigint")q.push("Euler input = "+x.euler);
      add("Sum",x.sum,x.sumExponent);add("Last term",x.last,x.lastExponent);
    }
    if(comp){
      q.push("");
      add("Left",comp.left,comp.precision);add("Right",comp.right,comp.precision);
      add("Difference",comp.difference,comp.precision);
      q.push("vₚ(difference) "+(comp.valuationExact?"= ":"≥ ")+comp.valuation);
      if(comp.liftWarning)q.push(comp.liftWarning);
      for(const [name,x] of Object.entries(comp.invariants??{}))
        q.push(name+" = "+x.value+(x.precision===null?"":" mod p^"+x.precision));
    }
    if(r.spotCheck)q.push("Direct spot-check · "+(r.spotCheck.passed?"passed":r.spotCheck.error??"mismatch"));
    if(r.research)for(const [key,value] of Object.entries(r.research)){
      const label=key.replace(/([a-z])([A-Z])/g,"$1 $2");
      q.push(label+" = "+value);
    }
    $("detail").textContent=q.join("\n");$("copy").disabled=false;
    renderDigits(r,comp,balanced);
    $("sage").disabled=!audit.script(r,lastConfig);
  }
  $("digits").onchange=()=>inspect(selected);
  function tableRow(r,i){
      const tr=document.createElement("tr"),td=cell(tr,"");
      if(["Filtered","Ineligible"].includes(r.status))tr.className="skipped";
      const btn=document.createElement("button");btn.type="button";btn.textContent=String(r.p);btn.title=String(r.p);
      btn.onclick=()=>inspect(i);td.append(btn);
      cell(tr,r.status,["Differs","Error","Counterexample","Audit mismatch"].includes(r.status)?"bad":["Agrees","Hit","Survives","Zero digit"].includes(r.status)?"good":"");
      timing.annotate(r);
      cell(tr,summary(r));
      for(const key of selectedColumns)cell(tr,String(workspace.value(key,r)));
      cell(tr,timing.format(r)).title=timing.description(r);return tr;
  }
  function append(records){
    const frag=document.createDocumentFragment();
    for(const r of records)frag.append(tableRow(r,rows.push(r)-1));
    $("rows").append(frag);
    if(selected<0&&rows.length){
      const first=rows.findIndex(row=>!hiddenRow(row));
      if(first>=0)inspect(first);
    }
    for(const id of ["json","csv","latex"])$(id).disabled=rows.length===0;
  }
  async function run(){
    if(active)return;
    if(fitTask){status("Stop the active fit before running another experiment.");return;}
    let c,parsed;
    try{c=config();c.analysis=workspace.settings(c);parsed=c.type==="none"?null:[experiments.parseExpr(c.left),experiments.parseExpr(c.right)];}
    catch(e){status(e.message,true);return;}
    const useNative=nativeAvailable&&Boolean(c.research||c.a.family==="hyper"||c.b?.family==="hyper"||c.modularForm?.mode==="eta");
    const task={cancelled:false, controller:new AbortController()};
    clearRun();active=task;lastConfig=c;drawHeaders(c);rows=[];selected=-1;
    $("researchAggregate").hidden=true;
    $("rows").replaceChildren();clearDetail();
    lastFit=null;
    runManifest={engineVersion:audit.version,startedAt:new Date().toISOString(),state:"running",backend:useNative?"local native + JavaScript":"JavaScript"};
    $("fitResult").textContent="Use the completed rows to fit a discrepancy digit.";
    for(const id of ["run","csv","json","fit","fitExport"])$(id).disabled=true;
    $("cancel").disabled=false;status("Preparing prime list…");
    const pause=()=>new Promise(resolve=>setTimeout(resolve,0));
    await pause();
    const counts={};
    try{
      if(task.cancelled){status("Stopped");return;}
      if(c.modularForm?.mode==="eta"){
        status("Preparing exact eta coefficients through q^"+c.modularForm.bound+"…");
        c.traces=await modularView.prepareForRun(c.modularForm,task.controller.signal);
        traces=c.traces;showTraces();
      }
      const primes=await experiments.parsePrimes(c.primes,task,pause);
      if(task.cancelled){status("Stopped");return;}
      const batchSize=64;
      let batches={},chunk=[],tick=performance.now(),spots=0;
      runManifest.inputPrimeEntries=primes.length;
      for(let i=0;i<primes.length;i++){
        if(task.cancelled)break;
        const p=primes[i];
        if(useNative&&i%batchSize===0){
          status(rows.length+" / "+primes.length+" processed · native batch running");
          batches=await nativeBatch(primes.slice(i,i+batchSize),c,task);
          if(task.cancelled)break;
        }
        let r;
        try{
          r=c.research?research.run(p,c,batches.research?.get(p),useNative):
            experiments.runPrime(p,c,parsed,{a:batches.a?.get(p),b:batches.b?.get(p)});
          if(c.spot&&spots<8){
            const check=auditCheck(r);
            if(check){
              spots++;r.spotCheck=check;
              if(!check.passed)r.status="Audit mismatch";
            }
          }
        }catch(e){
          r=experiments.failedRow(p,e);
        }
        counts[r.status]=(counts[r.status]??0)+1;chunk.push(r);
        if(performance.now()-tick>30||chunk.length>=100||(useNative&&(i+1)%batchSize===0)){
          append(chunk);chunk=[];status(rows.length+" / "+primes.length+" processed");await pause();tick=performance.now();
        }
      }
      append(chunk);
      const aggregate=research.aggregate(rows,c.research);
      $("researchAggregate").hidden=!aggregate;
      $("researchAggregate").textContent=aggregate;
      const summary=Object.entries(counts).map(([s,n])=>n+" "+s.toLowerCase()).join(" · ");
      const needsNative=rows.some(row=>row.error===lab.standaloneCutoffMessage);
      status((task.cancelled?"Stopped · ":"")+summary+
        (needsNative?" · Start the native Workbench to evaluate larger cutoffs.":""));
    }catch(e){
      if(!task.cancelled){runManifest.state="error";runManifest.error=e.message;}
      status(task.cancelled?"Stopped · "+rows.length+" rows retained":e.message,!task.cancelled);
    }finally{
      if(runManifest.state==="running")runManifest.state=task.cancelled?"stopped":"completed";
      runManifest.finishedAt=new Date().toISOString();
      runManifest.rows=rows.length;
      runManifest.statusCounts=counts;
      active=null;$("run").disabled=false;$("cancel").disabled=true;
      refreshAnalysis();
    }
  }
  $("run").onclick=run;
  $("cancel").onclick=()=>{if(active){active.cancelled=true;active.controller?.abort();$("cancel").disabled=true;status("Stopping…");}};
  function download(name,content,type){
    const url=URL.createObjectURL(new Blob([content],{type})),link=document.createElement("a");
    link.href=url;link.download=name;document.body.append(link);link.click();link.remove();
    setTimeout(()=>URL.revokeObjectURL(url),2000);
  }
  $("offline").onclick=()=>download("Central-Binomial-Endpoint-Workbench-Extended.html",offlineSource,"text/html;charset=utf-8");
  $("showSource").onclick=()=>{
    const source=$("offlineSource");source.value=offlineSource;source.hidden=false;source.focus();source.select();
  };
  $("copy").onclick=async()=>{
    try{await navigator.clipboard.writeText($("detail").textContent);status("Copied exact result.");}
    catch{const selection=getSelection(),range=document.createRange();range.selectNodeContents($("detail"));
      selection.removeAllRanges();selection.addRange(range);status("Result selected. Press Ctrl+C.");}
  };
  $("save").onclick=()=>{
    try{const setup=config();setup.analysis=workspace.settings(setup);
      download("endpoint-experiment.json",jsonify({version:1,setup,...(setup.provenance?{experiment:setup.provenance}:{})}),"application/json");}
    catch(e){status(e.message,true);}
  };
  $("load").onclick=()=>$("setupFile").click();
  $("setupFile").onchange=async()=>{
    const file=$("setupFile").files[0];if(!file)return;
    try{
      if(file.size>4000000)throw Error("Setup file is too large");
      const v=JSON.parse(await file.text());
      if(v.version!==1)throw Error("Unsupported setup version");
      if(loadConfig(v.setup,v.experiment))status("Setup loaded. Run it to refresh the results.");
    }catch(e){status(e.message,true);}finally{$("setupFile").value="";}
  };
  $("openResults").onclick=()=>$("resultFile").click();
  $("resultFile").onchange=async()=>{
    const file=$("resultFile").files[0];
    if(!file||active||fitTask)return;
    try{
      if(file.size>64*1024*1024)throw Error("Result file exceeds 64 MB");
      const imported=resultFiles.decode(await file.text());
      if(active||fitTask)return;
      loadConfig(imported.setup,imported.provenance);
      lastConfig=config();
      rows=[];clearDetail();$("rows").replaceChildren();
      lastFit=null;runManifest=imported.manifest;
      $("fitExport").disabled=true;
      $("fitResult").textContent="Use the imported rows to fit a discrepancy digit.";
      append(imported.rows);
      const aggregate=runManifest.hitsOnly?"":research.aggregate(rows,lastConfig.research);
      $("researchAggregate").hidden=!aggregate;
      $("researchAggregate").textContent=aggregate;
      refreshAnalysis();
      const detail=runManifest.minValuation>0?" · "+runManifest.testable+" tested to valuation "+runManifest.minValuation:"";
      status(rows.length+" rows loaded"+(runManifest.hitsOnly?" · hits-only journal":"")+detail);
    }catch(error){status(error.message,true);}
    finally{$("resultFile").value="";}
  };
  $("sage").onclick=()=>{
    const script=audit.script(rows[selected],lastConfig);
    if(script)download("workbench-verify-"+rows[selected].p+".py",script,"text/plain;charset=utf-8");
  };
  $("json").onclick=()=>download("endpoint-results.json",jsonify({version:1,manifest:runManifest,
    setup:exportConfig(),analysis:refreshAnalysis(),fit:lastFit,results:rows}),"application/json");
  $("csv").onclick=()=>{
    const columns=["p","status","primality","family A","cutoff A","m A","sum A","sum exponent A",
      "last A","last exponent A","method A","Euler A","family B","cutoff B","m B","sum B","sum exponent B","last B",
      "last exponent B","method B","Euler B","left expression","right expression","removed exponent A","removed exponent B",
      "left residue","right residue","difference","common exponent","first differing digit","valuation",
      "valuation exact","ms","message","research details","spot check","timing source","modular form","coefficient source","exact ap","mfroot","mfroot exponent",...selectedColumns.map(k=>workspace.label(k,lastConfig))];
    const part=x=>[x?.family,x?.cutoff,x?.m,x?.sum,x?.sumExponent,x?.last,x?.lastExponent,x?.method,x?.euler];
    const records=rows.map(r=>{
      const c=discovery.rowComparison(r);
      return [r.p,r.status,r.primality,...part(r.a),...part(r.b),
      lastConfig.type==="none"?null:lastConfig.left,lastConfig.type==="none"?null:lastConfig.right,lastConfig.shiftA,lastConfig.shiftB,
      c?.left,c?.right,c?.difference,c?.precision,c?.firstDifferingDigit,c?.valuation,c?.valuationExact,
      r.milliseconds===undefined?"":timing.format(r),r.error,r.research?jsonify(r.research):null,r.spotCheck?jsonify(r.spotCheck):null,r.timingSource,lastConfig.modularForm?modularForms.definition(lastConfig.modularForm).name:null,lastConfig.traceName,c?.invariants?.ap?.value,c?.invariants?.mfroot?.value,c?.invariants?.mfroot?.precision,...selectedColumns.map(k=>workspace.value(k,r))];
    });
    const quote=v=>'"'+String(v??"").replaceAll('"','""')+'"';
    download("endpoint-results.csv","\uFEFF"+[columns,...records].map(r=>r.map(quote).join(",")).join("\r\n"),"text/csv;charset=utf-8");
  };
  $("latex").onclick=()=>{
    if(!lastConfig||!rows.length)return;
    try{const file=report.document(exportConfig(),rows,runManifest,lastFit);
      download("workbench-statement.tex",file,"application/x-tex;charset=utf-8");}
    catch(e){status(e.message,true);}
  };
  for(const preset of [...studyPresets,...research.cases,...experiments.examples]){
    const card=document.createElement("article");card.className="panel";
    const title=document.createElement("h2");title.textContent=preset.title;
    const detail=document.createElement("p");detail.textContent=preset.detail;
    const cite=document.createElement("p"),link=document.createElement("a");
    link.href=preset.url;link.target="_blank";link.rel="noopener noreferrer";link.textContent=preset.citation;cite.append(link);
    const buttons=document.createElement("div");buttons.className="buttons";
    const btn=document.createElement("button");btn.textContent="Load experiment";
    btn.onclick=()=>loadConfig(preset.config?{...preset.config,title:preset.title,detail:preset.detail}:{
      research:preset.id,title:preset.title,primes:preset.primes,filter:preset.filter,threshold:preset.threshold,
      a:{family:"quarter",cut:"three-quarters",exponent:3,mode:"pair"}
    },preset.provenance??{literature:preset.citation,sources:[preset.url]});
    buttons.append(btn);card.append(title,detail,cite,buttons);$(preset.config?"cards":"researchCards").append(card);
  }
  loadConfig({primes:"1000000009",a:{family:"quarter",cut:"three-quarters",exponent:3,mode:"pair"}});
})(engine,experiments);
