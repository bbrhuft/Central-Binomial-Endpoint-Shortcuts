const experiments=(function createExperiments(engine){
  const cfg=(family,cut,exponent,mode="pair")=>({family,cut,exponent,mode});
  const examples=[
    {id:"sun",title:"Sun’s Half congruence",detail:"Test the unweighted Half sum against (2/p) modulo p² across residue classes modulo 8.",citation:"Sun, 2011 · Super congruences and Euler numbers",url:"https://arxiv.org/abs/1001.4453",config:{
      primes:"11..199, 1000000007",a:cfg("eighth","half",2),b:null,left:"S",right:"chi",shiftA:0,shiftB:0}},
    {id:"euler",title:"When the Euler correction vanishes",detail:"At three primes from Meštrović’s search, compare the corrected lower-quarter pair with the formula seeded by zero. The p = 13 row is a control with a nonzero correction.",citation:"Cosgrave & Dilcher, 2010 · Theorem 3; Meštrović, 2014 · §3",url:"https://doi.org/10.1090/S0025-5718-2014-02814-7",config:{
      primes:"13, 149, 241, 2946901",a:cfg("quarter","quarter",3),b:cfg("quarter","quarter",3),left:"T",right:"T2",shiftA:0,shiftB:0,slow:true,eulerB:"0"}},
    {id:"half",title:"Half valuation by rank",detail:"For weighted fifth powers, test the exact telescope through Half at mixed precision. The sum has five zero base-p digits starting at the units digit.",citation:"Morley, 1895 · Central binomial congruence",url:"https://www.jstor.org/stable/1967516",config:{
      primes:"5..151, 1000000007",a:cfg("power-5","half",8,"mixed"),b:null,left:"S",right:"T",shiftA:5,shiftB:0}},
    {id:"deep",title:"Jacobsthal depth comparison",detail:"Normalize weighted cube sums at p−1 and p²−1 by their geometric factors and known p-powers. The p⁸ ceiling leaves two common unit digits.",citation:"Meštrović, 2011 · Jacobsthal–Ljunggren congruences",url:"https://dml.cz/handle/10338.dmlcz/142040",config:{
      primes:"5..151, 1000000007",a:cfg("power-3","full",6),b:cfg("power-3","p^2-1",8),left:"4^(3*m)*S",right:"4^(3*m2)*S2",shiftA:3,shiftB:6}},
    {id:"reflect",title:"Upper-quarter reflection",detail:"Check the modulo-p³ result at three-quarters against exact summation at small eligible primes.",citation:"Chowla, Dwork & Evans, 1986 · Quarter binomial; Lehmer, 1938 · Harmonic congruences",url:"https://doi.org/10.1016/0022-314X(86)90102-2",config:{
      primes:"5..257",filter:"4",a:cfg("weighted-eighth","three-quarters",3),b:null,left:"S",right:"S2",shiftA:0,shiftB:0,direct:true}},
    {id:"jacobi",title:"Jacobi reflection at two-thirds",detail:"Check the sum of the sixth-power p⁸ query against direct sums at primes p ≡ 1 (mod 6). Switch S to T in the comparison to inspect the last term.",citation:"Cosgrave & Dilcher, 2010 · Theorem 5",url:"https://doi.org/10.4064/aa142-2-1",config:{
      primes:"7..271",filter:"6",a:cfg("power-6","two-thirds",8),b:null,left:"S",right:"S2",shiftA:0,shiftB:0,direct:true}},
    {id:"recover-half",title:"Recover Sun’s third digit",detail:"Evaluate the Half sum as a hypergeometric series modulo p³. Compare it with χ alone, then use Analysis to fit the discrepancy divided by p² to the proposed basis. The starting sample uses p ≡ 1 mod 4, where (−2/p) = χ. Select All to test the sign in both classes.",citation:"Sun, 2011 · Theorem 1.2",url:"https://arxiv.org/abs/1001.4453",config:{
      primes:"5..257",filter:"4",a:{...cfg("hyper","custom",3),series:{...lab.defaults,alpha:"1/2",beta:"",z:"1/2"}},
      left:"S",right:"chi",type:"expr"}},
    {id:"squared-half",title:"Sun’s squared Half congruence",detail:"Compare the hypergeometric Half sum of binomial squares with the Euler correction modulo p³.",citation:"Sun, 2011 · Theorem 1.2",url:"https://arxiv.org/abs/1001.4453",config:{
      primes:"5..257",filter:"4",a:{...cfg("hyper","custom",3),series:{...lab.defaults}},
      left:"S",right:"leg(-1,p)+p^2*E",type:"expr"}}
  ];
  function parseExpr(input){
    const s=input.replaceAll(/\s/g,"");
    if(s.length>400)throw Error("Expression too long");
    const ts=s.match(/\d+|[A-Za-z][A-Za-z0-9]*|[-+*/^(),]/g)??[];
    if(ts.join("")!==s)throw Error("Unsupported character in expression");
    const prec={"+":1,"-":1,"*":2,"/":2,"^":3};
    let i=0;
    function parse(min=1){
      let t=ts[i++], node;
      if(t==="+"||t==="-")node=["unary",t,parse(3)];
      else if(t==="("){node=parse();if(ts[i++]!==")")throw Error("Expected closing parenthesis");}
      else if(/^\d+$/.test(t??""))node=["number",BigInt(t)];
      else if(/^[A-Za-z][A-Za-z0-9]*$/.test(t??"")){
        if(ts[i]==="("){
          i++;
          const args=[parse()];
          while(ts[i]===","){i++;args.push(parse());}
          if(ts[i++]!==")")throw Error("Expected closing parenthesis");
          node=["call",t,args];
        }else node=["name",t];
      }
      else throw Error("Expected a number, variable, or parenthesis");
      while(prec[ts[i]]>=min){
        const op=ts[i++];node=[op,node,parse(prec[op]+(op==="^"?0:1))];
      }
      return node;
    }
    const root=parse();
    if(i!==ts.length)throw Error("Unexpected expression token");
    return {root};
  }
  function comparisons(p,A,B,left,right,shiftA,shiftB,traces,modularForm){
    const ctx=lab.expressionContext(p,A,B,{traces,modularForm});
    const x=ctx.evaluate(left.root),y=ctx.evaluate(right.root);
    const e=Math.min(x.e-shiftA,y.e-shiftB);
    const hasResidue = ctx.used.E?.precision === 1;
    const request = Math.max(A?.sumExponent??0,A?.lastExponent??0,B?.sumExponent??0,B?.lastExponent??0);
    const warn = hasResidue && (x.e < request || y.e < request || e < 1);
    if(e<1)throw Error("No common digits after normalization"+(warn?". "+liftedInvariants.warning:""));
    const a=p**BigInt(shiftA),b=p**BigInt(shiftB);
    if(x.value%a||y.value%b)throw Error("Expression is not divisible by the selected power of p");
    return {...lab.discrepancy(x.value/a,y.value/b,p,e),invariants:ctx.used,...(warn?{liftWarning:liftedInvariants.warning}:{})};
  }
  async function parsePrimes(input,task,pause){
    const all=new Map();
    const ranges=input.trim().split(/[\s,;]+/).filter(Boolean).map(s=>{
      if(!/^\d{1,310}(\.\.\d{1,310})?$/.test(s))throw Error("Use decimal primes or ranges such as 101..251");
      return s.split("..").map(BigInt);
    });
    let scanned=0n;
    for(const [a,b] of ranges){
      if(b===undefined)continue;
      if(a>b)throw Error("Range start must be at or below its end");
      if(b>=(1n<<64n))throw Error("Range endpoints must be below 2⁶⁴");
      const size=b-a+1n;
      if(size>250000n)throw Error("A range can span at most 250,000 integers");
      scanned+=size;
      if(scanned>500000n)throw Error("Limit range scanning to 500,000 integers per sweep");
    }

    function add(p){
      all.set(String(p),p);
      if(all.size>25000)throw Error("Limit a sweep to 25,000 prime entries");
    }

    let checked=0,tick=performance.now();
    for(const [a,b] of ranges){
      if(b===undefined){
        add(a);
        continue;
      }
      for(let q=a;q<=b;q++){
        if(engine.prime(q))add(q);
        if(++checked%128===0&&performance.now()-tick>25){
          await pause();
          if(task.cancelled)return [];
          tick=performance.now();
        }
      }
    }
    if(!all.size)throw Error("Enter at least one prime");
    return [...all.values()];
  }
  function seedValue(input,p){
    if(!input?.trim())return undefined;
    if(/^[+-]?\d{1,310}$/.test(input.trim()))return engine.mod(BigInt(input.trim()),p);
    for(const item of input.trim().split(/[\s,;]+/)){
      if(!/^\d{1,310}:[+-]?\d{1,310}$/.test(item))throw Error("Use an integer or p:residue entries");
      const [q,e]=item.split(":").map(BigInt);
      if(q===p)return engine.mod(e,p);
    }
    return undefined;
  }
  function runPrime(p,c,parsed,native={},certificate){
    const {a,b}=c;
    if(c.filter&&p%BigInt(c.filter)!==1n)return {p,status:"Filtered"};
    const primality=certificate??engine.validate(p,c.assume);
    if(!engine.routes[a.family]?.[a.cut]||(b&&!engine.routes[b.family]?.[b.cut]))throw Error("Unavailable route");
    if(a.family!=="hyper")engine.cutoff(p,a.family,a.cut);
    if(b&&b.family!=="hyper")engine.cutoff(p,b.family,b.cut);
    const start=performance.now();
    let correction;
    let nativeTime=0;
    function query(track,seed,entry){
      if(track.family==="hyper"){
        const {elapsed,...result}=lab.getSeries(p,track,entry);
        nativeTime+=elapsed;
        return result;
      }
      const computeEuler=track.cut==="quarter"&&track.exponent===3&&seed===undefined&&c.slow;
      if(computeEuler){correction??=engine.euler(p);seed=correction;}
      const result=engine.evaluate(p,track.family,track.cut,track.exponent,track.mode,seed);
      return {...result,rank:engine.rank(track.family),family:track.family,cutoff:track.cut,euler:seed,
        method:computeEuler?"Cosgrave–Dilcher with direct Euler correction":result.method};
    }
    const A=query(a,seedValue(c.eulerA,p),native.a);
    let B=b?query(b,seedValue(c.eulerB,p),native.b):null;
    if(c.direct){
      const directA=reference(p,A);
      B={...A,...directA,sumExponent:A.sumExponent,lastExponent:A.sumExponent,euler:undefined,method:"Direct reference"};
    }
    const compare=parsed?comparisons(p,A,B,parsed[0],parsed[1],c.shiftA??0,c.shiftB??0,c.traces,c.modularForm):null;
    const usesNative=Boolean(native.a||native.b), localTime=performance.now()-start;
    const milliseconds=certificate ? localTime+nativeTime : usesNative ? nativeTime : localTime;
    const timingSource=certificate ? "Headless" : usesNative ? "Native" : "Browser";
    return {p,status:compare?(compare.firstDifferingDigit===null?"Agrees":"Differs"):"Evaluated",
      primality,a:A,b:B,compare,milliseconds,timingSource};
  }
  function reference(p,A){
    if(A.family==="hyper")return lab.seriesDirect(p,A.m,A.sumExponent,lab.parameters(A.series),true);
    const [sum,last]=engine.direct(p,A.family,A.m,A.sumExponent);
    return {sum,last};
  }
  function validateQuerySetup(c){
    function route(r){
      if(!r||!["pair","mixed","sum"].includes(r.mode)||!Number.isInteger(r.exponent)||
        r.exponent<1||r.exponent>engine.max(r.family,r.cut,r.mode))
        throw Error("Invalid endpoint in saved setup");
      if(r.family==="hyper"){
        if(r.mode!=="pair"||!r.series)throw Error("Hypergeometric queries return a residue pair");
        lab.parameters(r.series);
      }
    }
    if(!c||typeof c.primes!=="string"||c.primes.length>100000||!["none","expr","query","direct"].includes(c.type))
      throw Error("Invalid workbench setup");
    route(c.a);if(c.type==="query")route(c.b);
    if(c.filter!==undefined&&!["","4","6"].includes(c.filter))throw Error("Invalid prime filter");
    if(c.modularForm){
      const def=modularForms.definition(c.modularForm);
      if(def.rows&&modularForms.offset24(def.rows)%24!==0)
        throw Error("Prime-index comparisons require an integral leading q-exponent");
    }
    if(c.traces!==null&&c.traces!==undefined){
      if(typeof c.traces!=="object"||Array.isArray(c.traces))throw Error("Invalid trace table");
      const entries=Object.entries(c.traces);
      if(entries.length>25000||entries.some(([p,v])=>!/^\d{1,310}$/.test(p)||typeof v!=="string"||!/^[-+]?\d{1,310}$/.test(v)))
        throw Error("Invalid trace table in setup");
      if(c.modularForm?.mode==="table")modularForms.validateTable(c.traces);
    }
    for(const name of ["shiftA","shiftB"])
      if(!Number.isInteger(c[name])||c[name]<0||c[name]>7)throw Error("Invalid normalization exponent");
    for(const k of ["left","right","eulerA","eulerB"])
      if(c[k]!==undefined&&typeof c[k]!=="string")throw Error("Invalid text field");
    return c;
  }
  function failedRow(p,error){
    const s=error.message;
    return {p,status:/^Requires |^Ineligible|^Prime too small|^Half offset|^Cutoff below/.test(s)?"Ineligible":"Error",error:s};
  }
  return {examples,parseExpr,parsePrimes,runPrime,reference,validateQuerySetup,failedRow};
})(engine);
