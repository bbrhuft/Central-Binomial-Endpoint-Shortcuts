const modularForms = (() => {
  const limits={browser:10000,native:40000,maxFactors:12,maxPower:48};
  const presets={
    kilbourn:{name:"Kilbourn’s level-8 form",level:"8",weight:4,discriminant:1,factors:[[2,4],[4,4]],label:"8.4.a.a",
      source:"https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/8/4/a/a/"},
    delta:{name:"Ramanujan’s Delta",level:"1",weight:12,discriminant:1,factors:[[1,24]],label:"1.12.a.a",
      source:"https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/1/12/a/a/"}
  };
  const integer=(n,min,max)=>Number.isSafeInteger(n)&&n>=min&&n<=max;
  function factors(rows){
    if(!Array.isArray(rows)||rows.length>limits.maxFactors)throw Error("Use up to twelve eta factors");
    const sums=new Map();let total=0;
    for(const row of rows){
      if(!Array.isArray(row)||row.length!==2||!integer(row[0],1,1000000)||!integer(row[1],0,limits.maxPower))
        throw Error("Each multiplier must be 1–1,000,000 and each exponent 0–48");
      total+=row[1];
      if(total>limits.maxPower)throw Error("The sum of eta exponents exceeds 48");
      if(row[1])sums.set(row[0],(sums.get(row[0])??0)+row[1]);
    }
    return [...sums].sort((a,b)=>a[0]-b[0]);
  }
  function offset24(rows){return rows.reduce((a,[d,r])=>a+d*r,0);}
  function fundDisc(D){
    if(!integer(D,-1000000,1000000)||!D)return false;
    if(D===1)return true;
    const residue=(n,m)=>(n%m+m)%m;
    let u=D;
    if(residue(D,4)!==1){
      if(D%4||![2,3].includes(residue(D/4,4)))return false;
      u=D/4;
    }
    u=Math.abs(u);for(let t=2;t*t<=u;t++){if(u%(t*t)===0)return false;}
    return true;
  }
  function validateMeta(m){
    if(!m||typeof m.name!=="string"||!m.name.trim()||m.name.length>200||
      typeof m.source!=="string"||!m.source.trim()||m.source.length>1000)throw Error("Enter the eigenform name and its identification source");
    if(typeof m.level!=="string"||!/^[1-9]\d{0,309}$/.test(m.level))throw Error("Enter a positive integral level");
    if(!integer(m.weight,2,10000))throw Error("Eigenform weight must be an integer from 2 to 10,000");
    if(!fundDisc(m.discriminant))throw Error("Use 1 for the trivial character or a fundamental discriminant with |D| ≤ 1,000,000");
    if(BigInt(m.level)%BigInt(Math.abs(m.discriminant)))throw Error("The character conductor |D| must divide the level");
    if((m.discriminant<0)!==Boolean(m.weight%2))throw Error("The character parity must agree with the weight");
    return {name:m.name.trim(),level:m.level,weight:m.weight,discriminant:m.discriminant,source:m.source.trim()};
  }
  function initial(kind="kilbourn"){
    return {kind,mode:kind==="imported"?"table":"eta",bound:500,prime:"5",exponent:4};
  }
  function definition(spec){
    if(!spec||!["kilbourn","delta","custom","imported"].includes(spec.kind)||
       !["eta","table"].includes(spec.mode)||spec.kind==="imported"&&spec.mode==="eta")
      throw Error("Unknown modular-form definition or coefficient source");
    if(!integer(spec.bound,1,limits.native))throw Error("Choose an inclusive bound from 1 to "+limits.native.toLocaleString("en-US"));
    if(!integer(spec.exponent,1,8)||typeof spec.prime!=="string"||!/^\d{1,310}$/.test(spec.prime))throw Error("Choose a decimal inspector prime and exponent 1–8");
    const preset=presets[spec.kind];
    const rows=preset?preset.factors:spec.kind==="custom"?factors(spec.factors):null;
    const meta=preset??(spec.eigenform?validateMeta(spec.eigenform):null);
    if(meta&&rows){
      if(offset24(rows)!==24||rows.reduce((s,[,r])=>s+r,0)!==2*meta.weight)
        throw Error("A documented normalized eigenform must start at q¹ and match the eta-product weight");
    }
    return {rows,meta,name:meta?.name??(rows?"Custom eta product":"Supplied coefficients")};
  }
  // Factor the Euler product using the sparse pentagonal series, and its cube
  // using Jacobi's triangular series. Indices below are relative to q^(offset/24).
  function* expansion(raw,bound,ceiling=limits.browser){
    const rows=factors(raw);
    if(!integer(bound,1,ceiling))throw Error("This engine generates through q^"+ceiling+" inclusive");
    const shift=offset24(rows),length=Math.max(0,Math.floor(bound-shift/24)+1);
    let series=Array(length).fill(0n);
    if(length)series[0]=1n;
    for(const [d,r] of rows){
      const triple=Math.floor(r/3);
      for(let pass=0;pass<triple+r%3;pass++){
        const next=series.slice();
        for(let j=1;;j++){
          const tri=pass<triple,first=d*j*(tri?j+1:3*j-1)/2;
          if(first>=length)break;
          const sign=j%2?-1n:1n,coef=sign*BigInt(tri?2*j+1:1);
          const offsets=tri?[first]:[first,first+d*j];
          for(const k of offsets){
            for(let i=0;i<length-k;i++){
              if(series[i]!==0n)next[i+k]+=series[i]*coef;
            }
          }
          yield;
        }
        series=next;
      }
    }
    return {offset24:shift,coefficients:series};
  }
  async function generate(rows,bound,signal){
    const iterator=expansion(rows,bound);
    let tick=performance.now();
    for(;;){
      if(signal?.aborted)throw Error("Generation stopped");
      const step=iterator.next();if(step.done)return step.value;
      if(performance.now()-tick>16){await new Promise(r=>setTimeout(r,0));tick=performance.now();}
    }
  }
  function primeIndices(bound){
    const composite=new Uint8Array(bound+1),primes=[];
    for(let i=2;i<=bound;i++){
      if(composite[i])continue;
      primes.push(i);
      for(let j=i*i;j<=bound;j+=i)composite[j]=1;
    }
    return primes;
  }
  function primeTable(series,bound){
    if(series.offset24%24)throw Error("Prime-index coefficients require integral q-exponents");
    const shift=series.offset24/24;
    return Object.fromEntries(primeIndices(bound).map(p=>[p,String(p<shift?0n:series.coefficients[p-shift])]));
  }
  function levelCheck(meta,p){
    if(!meta)throw Error("Requires a documented normalized eigenform for mfroot");
    if(BigInt(meta.level)%p===0n)throw Error("Ineligible · level prime (p divides N)");
  }
  function character(D,p){
    if(D===1)return 1;
    if(p===2n){const x=(D%8+8)%8;return x%2===0?0:x===1||x===7?1:-1;}
    const v=engine.pow(BigInt(D),(p-1n)/2n,p);
    return v===p-1n?-1:Number(v);
  }
  function validateTable(table){
    for(const index of Object.keys(table)){
      const p=BigInt(index);
      if(p<2n||(p<2n**64n&&!engine.prime(p)))throw Error("Composite or invalid index in coefficient table: "+index);
    }
  }
  function coefficient(p,spec,table){
    if(spec?.mode==="eta"&&p>BigInt(spec.bound))throw Error("Requires coefficient at q^"+p+" · generated bound is "+spec.bound);
    if(!table||!Object.hasOwn(table,p))throw Error("Requires a supplied coefficient a_p for p = "+p);
    return BigInt(table[p]);
  }
  function unitRoot(p,ap,k,eps,e){
    if(ap%p===0n)throw Error("Ineligible · nonordinary prime (p divides a_p)");
    const M=p**BigInt(e),det=k-1>=e?0n:BigInt(eps)*p**BigInt(k-1);
    const trace=engine.mod(ap,M);
    let x=engine.mod(trace,p);
    for(let digits=1;digits<e;digits*=2){
      const modulus=p**BigInt(Math.min(e,digits*2));
      x=engine.mod(x-(x*(x-trace)+det)*engine.inv(2n*x-trace,modulus),modulus);
    }
    if(x%p!==engine.mod(ap,p)||engine.mod(x*(x-trace)+det,M)!==0n)throw Error("Hecke polynomial root verification failed");
    return x;
  }
  function inspect(p,spec,table,e){
    const {meta}=definition(spec);
    levelCheck(meta,p);
    const ap=coefficient(p,spec,table),eps=character(meta.discriminant,p);
    if(Math.abs(eps)!==1)throw Error("Character is not a unit at this prime");
    return {ap,eps,root:unitRoot(p,ap,meta.weight,eps,e)};
  }
  return {limits,presets,initial,definition,factors,offset24,expansion,generate,primeIndices,primeTable,validateTable,coefficient,levelCheck,character,unitRoot,inspect};
})();
