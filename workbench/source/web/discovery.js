const discovery = (() => {
  function rowComparison(row){
    return row.compare??row.researchComparison;
  }
  function stratify(rows,modulus,extra){
    const groups=new Map();
    for(const row of rows){
      const c=rowComparison(row);
      if(!c||row.spotCheck?.passed===false||row.status==="Audit mismatch")continue;
      const r=Number(row.p%BigInt(modulus));
      if(!groups.has(r))groups.set(r,{r,rows:0,agree:0,extra:0,tested:0,minimum:Infinity,exact:false});
      const g=groups.get(r);
      g.rows++;
      if(!c.valuationExact)g.agree++;
      if(c.valuation<g.minimum){g.minimum=c.valuation;g.exact=c.valuationExact;}
      else if(c.valuation===g.minimum&&c.valuationExact)g.exact=true;
      if(c.precision>=extra){
        g.tested++;
        if(c.valuation>=extra)g.extra++;
      }
    }
    return [...groups.values()].sort((a,b)=>a.r-b.r);
  }
  function fromRow(row,setup){
    const r=row.research;
    let a=row.a;
    if(!a&&r?.cutoff!==undefined){
      a={m:r.cutoff};
      if(r.halfSumModP4!==undefined)Object.assign(a,{sum:r.halfSumModP4,last:r.lastTermModP4,sumExponent:4,lastExponent:4});
    }
    return lab.expressionContext(row.p,a,row.b,{
      modularForm:setup?.modularForm,traces:setup?.traces??(row.compare?.invariants?.ap?{[row.p]:row.compare.invariants.ap.value}:null), euler:r?.eulerResidue, binomial:r?.binomialModP4, normalized:r?.normalizedBinomialModP4
    });
  }
  function makePulse(task){
    let tick=performance.now();
    return function pulse(){
      if(task.cancelled)throw Error("Fit stopped");
      if(performance.now()-tick>30)return new Promise(resolve=>setTimeout(resolve,0)).then(()=>{
        if(task.cancelled)throw Error("Fit stopped");
        tick=performance.now();
      });
    }
  }
  async function prepare(rows,setup,settings,task){
    const {basis,power,height}=settings;
    if(!Number.isInteger(power)||power<0||power>7)throw Error("Choose a power from 0 to 7");
    if(!Number.isInteger(height)||height<1||height>1000000)throw Error("Choose a coefficient height from 1 to 1,000,000");
    if(!basis.length||basis.length>8)throw Error("Enter between one and eight basis expressions on separate lines");
    const ast=basis.map(text=>experiments.parseExpr(text).root);
    const samples=[], unavailable=[];
    const pulse=makePulse(task);
    let noDigit=0, missingEulerDigit=false;
    for(const row of rows){
      const pause=pulse();if(pause)await pause;
      const c=rowComparison(row);
      if(c && c.precision<=power && c.invariants?.E?.precision===1)missingEulerDigit=true;
      if(!c||row.spotCheck?.passed===false||c.precision<=power||c.valuation<power){noDigit++;continue;}
      try{
        const ctx=fromRow(row,setup);
        const features=ast.map(root=>{
          const x=ctx.evaluate(root);
          if(x.e<1)throw Error("Basis feature has no known digit");
          return engine.mod(x.value,row.p);
        });
        samples.push({p:row.p,x:features,d:c.difference/(row.p**BigInt(power))%row.p});
      }catch(err){
        unavailable.push({p:row.p,reason:err.message});
      }
    }
    samples.sort((a,b)=>a.p<b.p?-1:a.p>b.p?1:0);
    if(samples.length<basis.length+3){
      const failure=unavailable[0];
      throw Error("Need at least "+(basis.length+3)+" usable distinct primes. Found "+samples.length+
        (failure?" · p = "+failure.p+" · "+failure.reason:"")+(missingEulerDigit?" · "+liftedInvariants.warning:""));
    }
    const testCount=Math.min(samples.length-basis.length-1,Math.max(2,Math.floor(samples.length*0.3)));
    const split=samples.length-testCount;
    const train=samples.slice(0,split),holdout=samples.slice(split);
    const collisions=[];
    for(let i=0;i<basis.length;i++)for(let j=i+1;j<basis.length;j++){
      if(train.every(sample=>sample.x[i]===sample.x[j]))collisions.push([basis[i],basis[j]]);
    }
    return {train,holdout,noDigit,unavailable,missingEulerDigit,collisions};
  }
  async function fit(rows,setup,settings,task,prepared){
    const {basis,height}=settings;
    const {train,holdout,noDigit,unavailable,missingEulerDigit,collisions}=prepared??await prepare(rows,setup,settings,task);
    const found=await modularRelations.find(train,holdout,basis.length,height,makePulse(task));
    return {settings,collisions,training:train.map(row=>row.p),holdout:holdout.map(row=>row.p),
      ...(missingEulerDigit?{liftWarning:liftedInvariants.warning}:{}),noDigit,unavailableCount:unavailable.length,unavailableExamples:unavailable.slice(0,5),
      ...found};
  }
  return {rowComparison,stratify,prepare,fit};
})();
