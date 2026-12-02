const resultFiles = (() => {
  function exact(value){
    if(typeof value!=="string"||!/^[-+]?\d{1,2500}$/.test(value))throw Error("Expected an exact integer string in result file");
    return BigInt(value);
  }
  function precision(value){
    if(!Number.isInteger(value)||value<1||value>8)throw Error("Invalid precision in result file");
    return value;
  }
  function query(raw){
    if(!raw)return null;
    if(!Object.hasOwn(engine.routes,raw.family))throw Error("Unknown summand in result file");
    return {family:raw.family,cutoff:raw.cutoff,series:raw.series,
      m:exact(raw.m),sum:exact(raw.sum),last:raw.last===null?null:exact(raw.last),
      sumExponent:precision(raw.sumExponent),lastExponent:raw.last===null?0:precision(raw.lastExponent),
      rank:engine.rank(raw.family),method:raw.method,euler:raw.euler===undefined?undefined:exact(raw.euler)};
  }
  const numbers=new Set(["cutoff","eulerResidue","centeredResidue","threshold","binomialModP4",
    "wolstenholmeDigit","weightedCubeSumModP7","weightedCubeLastTermModP7","gaussComponent","unitRootModP4",
    "normalizedBinomialModP4","predictedThirdDigit","thirdDigit","fourthDigit","halfSumModP4","lastTermModP4","legendreTwo","legendreMinusTwo"]);
  function researchFields(raw){
    return Object.fromEntries(Object.entries(raw).map(([k,v])=>[k,numbers.has(k)?exact(v):v]));
  }
  function browserRow(raw){
    const p=exact(raw.p);
    const comparison=c=>c?{...lab.discrepancy(exact(c.left),exact(c.right),p,precision(c.precision)),
      invariants:c.invariants,liftWarning:c.liftWarning}:undefined;
    return {p,status:raw.status,note:raw.note,error:raw.error,primality:raw.primality,milliseconds:raw.milliseconds,timingSource:raw.timingSource,browserClockStep:raw.browserClockStep,
      a:query(raw.a),b:query(raw.b),spotCheck:raw.spotCheck,compare:comparison(raw.compare),
      research:raw.research?researchFields(raw.research):undefined,
      researchComparison:comparison(raw.researchComparison)};
  }
  function nativeRow(raw,setup){
    const p=exact(raw.p),row={p,status:raw.error?"Error":raw.status,error:raw.error,
      primality:raw.primality,milliseconds:raw.milliseconds,timingSource:raw.timingSource??"Native"};
    if(raw.error)return row;
    const mode=setup.research;
    if(!mode){
      row.a=query({family:"hyper",cutoff:setup.a.series.cutoff,series:setup.a.series,m:raw.m,
        sum:raw.sum,last:raw.last,sumExponent:raw.precision,lastExponent:raw.precision,method:raw.method});
      return row;
    }
    const fields={id:mode,source:research.byId[mode].citation,method:raw.method,
      ...Object.fromEntries(Object.entries(raw).filter(([k])=>numbers.has(k)))};
    fields.cutoff=String(mode==="wolstenholme-digit"?p-1n:mode==="sun-fourth"?(p-1n)/2n:(p-1n)/4n);
    if(mode==="euler-windows"){
      fields.threshold=String(setup.threshold);
      fields.uniformHitProbability=Number(2n*BigInt(setup.threshold)+1n<p?2n*BigInt(setup.threshold)+1n:p)/Number(p);
      row.note="Centered E = "+raw.centeredResidue;
    }
    if(mode==="sun-fourth"){
      fields.halfSumModP4=raw.sum;
      fields.lastTermModP4=raw.last;
      fields.legendreTwo=[1n,7n].includes(p%8n)?"1":"-1";
      row.researchComparison=lab.discrepancy(exact(raw.sum),exact(fields.legendreTwo),p,4);
    }
    if(mode==="quarter-fourth"&&raw.normalizedBinomialModP4!==undefined)
      row.researchComparison=lab.discrepancy(exact(raw.normalizedBinomialModP4),1n,p,4);
    if(mode==="wolstenholme-digit"){
      fields.wolstenholmeDigit=raw.fourthDigit;
      row.researchComparison=lab.discrepancy(exact(raw.binomialModP4),1n,p,4);
    }
    if(raw.fourthDigit!==undefined)row.note=row.status==="Control"?"First difference at digit 3":"Fourth digit "+raw.fourthDigit;
    else if(mode==="quarter-fourth")row.note="Nonzero Euler residue · screened out";
    row.research=researchFields(fields);
    return row;
  }
  function decode(text){
    const data=text.trim();
    let document;
    try{document=JSON.parse(data);}catch{}
    let rows,setup,manifest,provenance;
    if(document&&Array.isArray(document.results)){
      ({setup,manifest}=document);
      if(document.results.length>25000)throw Error("Open results accepts up to 25,000 rows");
      if(setup&&!setup.analysis&&(document.fit?.settings||document.analysis)){
        const old=document.analysis??{},fit=document.fit?.settings??{};
        setup={...setup,analysis:{...fit,...([4,8,12,24].includes(old.modulus)?{classMod:old.modulus}:{}),
          ...(Number.isInteger(old.extra)&&old.extra>=1&&old.extra<=8?{threshold:old.extra}:{})}};
      }
      rows=document.results.map(browserRow);
      manifest={...manifest,imported:true,rows:rows.length};
    }else{
      const lines=text.split(/\r?\n/);
      const header=JSON.parse(lines[0]);
      if(header.type!=="header"||header.savedSetup?.version!==1)throw Error("Open a Workbench JSON export or native JSONL journal");
      setup=header.savedSetup.setup;
      provenance=header.savedSetup.experiment;
      const records=[];
      let cursor=header.cursor,evaluated=0,testable=0;
      for(let i=1;i<lines.length;i++){
        const line=lines[i];
        if(!line)continue;
        let item;
        try{item=JSON.parse(line);}
        catch(error){if(i===lines.length-1)break;throw error;}
        if(item.type!=="batch"||(item.rows!==undefined&&!Array.isArray(item.rows)))throw Error("Invalid checkpoint record");
        if(records.length+(item.rows?.length??0)>25000)throw Error("Open results accepts up to 25,000 rows. Export a smaller interval or use -hits-only.");
        records.push(...(item.rows??[]));
        evaluated+=item.evaluated??item.rows?.length??0;
        testable+=item.testable??0;
        cursor=item.cursor;
      }
      rows=header.rowFormat==="comparison"?records.map(browserRow):records.map(row=>nativeRow(row,setup));
      manifest={engineVersion:header.engineVersion,setupSha256:header.setupSha256,backend:"native headless",
        state:cursor.next===0?"completed":"checkpoint",hitsOnly:Boolean(header.hitsOnly),minValuation:header.minValuation??0,evaluated,testable,rows:rows.length,imported:true};
    }
    if(!setup)throw Error("The result file is missing its setup");
    const seen=new Set();
    for(const row of rows){
      if(row.p<2n||seen.has(row.p))throw Error("Invalid or duplicate prime key in result file");
      seen.add(row.p);
    }
    return {setup,manifest,rows,provenance:provenance??setup.provenance};
  }
  return {decode};
})();
