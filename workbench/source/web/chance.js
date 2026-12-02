const chance = (() => {
  function probability(p){
    const shift=Math.max(0,p.toString(2).length-52);
    return 2**(-shift)/Number(p>>BigInt(shift));
  }
  // The last bin is absorbing, so forming a small upper tail never subtracts it from 1.
  function tail(probabilities,h,mean){
    if(!h)return {value:1};
    // E[binom(X,h)] <= mean^h/h! <= (e*mean/h)^h.
    const logBound=h*(1+Math.log(mean)-Math.log(h));
    if(logBound<-710)return {upperPower10:Math.floor(-logBound/Math.LN10)};
    const mass=new Float64Array(h);mass[0]=1;
    let above=0,steps=0;
    for(const q of probabilities){
      above+=mass[h-1]*q;
      for(let j=Math.min(++steps,h-1);j>0;j--)mass[j]=mass[j]*(1-q)+mass[j-1]*q;
      mass[0]*=1-q;
    }
    return {value:Math.min(1,above)};
  }
  function sample(rows,threshold,modulus,residue,manifest,setup){
    const selected=rows.filter(r=>residue==="all"||r.p%BigInt(modulus)===BigInt(residue));
    let noComparison=0,tooShort=0,below=0;
    const seen=new Set(),probs=[],hits=[],points=[];
    for(const row of selected){
      if(seen.has(row.p))continue;
      seen.add(row.p);
      const c=discovery.rowComparison(row);
      if(!c||row.spotCheck?.passed===false||row.status==="Audit mismatch"){noComparison++;continue;}
      points.push({p:row.p,v:c.valuation,exact:c.valuationExact});
      if(c.precision<threshold){tooShort++;continue;}
      if(c.valuation<threshold-1){below++;continue;}
      probs.push(probability(row.p));
      if(c.valuation>=threshold)hits.push(row.p);
    }
    const model={count:probs.length,hits,noComparison,tooShort,below};
    if(manifest?.hitsOnly)model.reason="The journal retained hits only. The sample needed for a probability is missing.";
    else if(manifest?.state!=="completed")model.reason="The chance calculation requires a completed sweep.";
    else if(setup&&threshold<=4&&(workspace.quarterTheorem(setup)||workspace.bauerTail(setup)))
      model.reason="Agreement through p⁴ is predicted by the cited formula. Choose a higher threshold and supply enough precision to test an extra digit.";
    else if(!probs.length)model.reason="No distinct prime meets the entry valuation and precision for this digit.";
    else{
      model.mean=probs.reduce((a,b)=>a+b,0);
      model.tail=tail(probs,hits.length,model.mean);
    }
    return {model,points};
  }
  return {sample,tail,probability};
})();
