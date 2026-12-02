const lab = (() => {
  const {mod,inv,pow} = engine;
  const nativePrimeLimit=1000000000000n, browserCutoffLimit=10000n;
  const standaloneCutoffMessage="Requires native backend for cutoffs above 10,000. Open the tab launched by Central-Binomial-Workbench.exe.";
  const defaults={alpha:"1/2,1/2",beta:"1",z:"1",weight:"1",cutoff:"1/2"};
  function gcd(a,b){
    for(a=a<0n?-a:a,b=b<0n?-b:b;b;)[a,b]=[b,a%b];
    return a;
  }
  function rational(text){
    if(typeof text!=="string"||!/^[-+]?\d{1,60}(\/\d{1,60})?$/.test(text.trim()))throw Error("Use exact rational numbers, such as -1/2");
    const [n,d=1n]=text.trim().split("/").map(BigInt);
    if(!d)throw Error("Rational denominator is zero");
    const g=gcd(n,d);
    return [n/g,d/g];
  }
  function parameters(spec){
    function list(text,empty){
      if(typeof text!=="string")throw Error("Missing hypergeometric list");
      if(empty&&!text.trim())return [];
      const items=text.split(",");
      if(items.length>8)throw Error("Use at most eight entries per list");
      return items.map(rational);
    }
    const [n,d]=rational(spec.cutoff),fraction=spec.cutoff.includes("/");
    if(n<0n||(fraction&&n>d))throw Error("Cutoff must be an integer m or a fraction of p−1 between 0 and 1");
    return {alpha:list(spec.alpha,true),beta:list(spec.beta,true),z:rational(spec.z),weight:list(spec.weight,false),
      cutoff:(p)=>fraction?(p-1n)*n/d:n};
  }
  function seriesDomain(p,m,q){
    for(const [,d] of [...q.alpha,...q.beta,q.z,...q.weight])
      if(d%p===0n)throw Error("Parameter or weight denominator is divisible by p");
    for(const [n,d] of q.beta)
      if(d===1n&&n<=0n&&n>-m)throw Error("Lower parameter gives a zero denominator within the truncation");
  }
  function ratio(q,k){
    let [n,d]=q.z;
    d*=k;
    for(const [a,b] of q.alpha){n*=a+(k-1n)*b;d*=b;}
    for(const [a,b] of q.beta){d*=a+(k-1n)*b;n*=b;}
    return [n,d];
  }
  function seriesDirect(p,m,e,q,exact=false){
    if(p<3n)throw Error("Requires an odd prime");
    if(m>(exact?200n:browserCutoffLimit)){
      if(exact)throw Error("Direct rational spot-check requires m ≤ 200");
      if(p>nativePrimeLimit)throw Error("Requires m ≤ 10,000 for browser evaluation at p > 10¹²");
      throw Error(standaloneCutoffMessage);
    }
    seriesDomain(p,m,q);
    const M=p**BigInt(e);
    const W=q.weight.map(([n,d])=>mod(n*inv(d,M),M));
    const weight=k=>W.reduceRight((s,c)=>(s*k+c)%M,0n);
    let sum=W[0],last=1n,unit=1n,order=0n,tn=1n,td=1n;
    for(let k=1n;k<=m;k++){
      let [n,d]=ratio(q,k);
      if(!n){last=0n;break;}
      if(exact){
        tn*=n;td*=d;
        const g=gcd(tn,td);tn/=g;td/=g;
        if(td%p===0n)throw Error("Term "+k+" is not p-integral");
        last=mod(tn*inv(td,M),M);
      }else{
        while(n%p===0n){n/=p;order++;}
        while(d%p===0n){d/=p;order--;}
        if(order<0n)throw Error("Term "+k+" is not p-integral");
        unit=mod(unit*mod(n,M)*inv(d,M),M);
        last=order<BigInt(e)?unit*p**order%M:0n;
      }
      sum=mod(sum+weight(k)*last,M);
    }
    return {sum,last};
  }
  function getSeries(p,track,native){
    const q=parameters(track.series),m=q.cutoff(p),e=track.exponent;
    if(p<3n)throw Error("Requires an odd prime");
    let sum,last,method,elapsed=0;
    if(native){
      if(native.error)throw Error(native.error);
      if(!native.series||BigInt(native.series.m)!==m)throw Error("Native cutoff mismatch");
      sum=BigInt(native.series.sum);last=BigInt(native.series.last);
      method=native.method;elapsed=native.milliseconds;
    }else{
      ({sum,last}=seriesDirect(p,m,e,q));
      method="JavaScript valuation-tracking recurrence";
    }
    return {m,sum,last,method,elapsed,sumExponent:e,lastExponent:e,rank:0,family:"hyper",
      cutoff:track.series.cutoff,series:track.series};
  }
  function traceTable(text){
    const lines=text.trim().split(/\r?\n/).filter(s=>s.trim());
    const columns=line=>line.split(",").map(s=>s.trim().replace(/^"([^"]*)"$/,"$1"));
    const [x,y]=columns(lines.shift()??"").map(s=>s.toLowerCase());
    if(x!=="p"||!["ap","a_p"].includes(y))throw Error("The trace CSV needs a p,ap or p,a_p header");
    const table=Object.create(null);
    if(lines.length>25000)throw Error("Trace CSV accepts up to 25,000 rows");
    for(const [i,line] of lines.entries()){
      const values=columns(line);
      if(values.length!==2||!/^\d{1,310}$/.test(values[0])||!/^[-+]?\d{1,310}$/.test(values[1]))
        throw Error("Invalid trace CSV on line "+(i+2));
      const p=String(BigInt(values[0])),value=String(BigInt(values[1]));
      if(BigInt(p)<2n)throw Error("Invalid prime key on line "+(i+2));
      if(Object.hasOwn(table,p))throw Error("Duplicate trace key "+p);
      table[p]=value;
    }
    if(!Object.keys(table).length)throw Error("Trace CSV is empty");
    return table;
  }
  function valuation(value,p,known){
    let v=0;
    while(v<known&&value%p===0n){value/=p;v++;}
    return v;
  }
  function discrepancy(left,right,p,precision){
    left=mod(left,p**BigInt(precision));
    right=mod(right,p**BigInt(precision));
    const difference=mod(left-right,p**BigInt(precision)),order=valuation(difference,p,precision);
    return {left,right,difference,precision,valuation:order,valuationExact:difference!==0n,firstDifferingDigit:difference===0n?null:order+1};
  }
  function digits(value,p,precision,balanced){
    const out=[];
    let n=mod(value,p**BigInt(precision));
    for(let i=0;i<precision;i++){
      let d=n%p;
      if(balanced&&2n*d>p)d-=p;
      out.push(d);
      n=(n-d)/p;
    }
    return out;
  }

  function expressionContext(p,A,B,options={}){
    const cap=8,M=p**8n;
    const entries=Object.create(null),used=Object.create(null),cache=new Map();
    const known=(value,e=cap)=>({value:mod(value,p**BigInt(e)),e});
    const exact=value=>({value,e:Infinity});
    const put=(name,value,e)=>{if(value!==undefined&&value!==null)entries[name]=e===undefined?exact(value):known(value,e);};
    const chi=[1n,7n].includes(p%8n)?1n:-1n;
    put("p",p);put("chi",chi);
    for(const [x,suffix] of [[A,""],[B,"2"]]){
      if(!x)continue;
      put("m"+suffix,x.m);put("r"+suffix,BigInt(x.rank??0));
      put("S"+suffix,x.sum,x.sumExponent);put("T"+suffix,x.last,x.lastExponent);
    }
    const eulerInput=options.euler??A?.euler;
    put("E",eulerInput,1);
    put("C",options.binomial,4);
    put("Q",options.normalized,4);
    if(!options.modularForm&&options.traces&&Object.hasOwn(options.traces,p))put("ap",BigInt(options.traces[p]));

    function memo(key,compute){
      if(!cache.has(key))cache.set(key,compute());
      const entry=cache.get(key);
      used[key]={value:entry.value,precision:Number.isFinite(entry.e)?entry.e:null};
      return entry;
    }
    const symbol=(name)=>{
      if(Object.hasOwn(entries,name)){
        const value=entries[name];
        if(["E","ap","C","Q"].includes(name))used[name]={value:value.value,precision:Number.isFinite(value.e)?value.e:null};
        return value;
      }
      if(name==="E")return memo("E",()=>{
        if(p>=5n&&p<=engine.eulerLimit)return known(engine.euler(p),1);
        throw Error("E needs a supplied residue or a supported direct Euler calculation");
      });
      if(["a","b","c","d","R"].includes(name)){
        if(name==="R")return memo(name,()=>{
          const t=2n*symbol("a").value;
          let root=t;
          for(let i=0;i<3;i++)root=mod(root-(root*(root-t)+p)*inv(2n*root-t,M),M);
          return known(root);
        });
        if(!Object.hasOwn(entries,name)){
          if(name==="a"||name==="b"){
            if(p%4n!==1n)throw Error("a and b require p ≡ 1 (mod 4)");
            const [u,v]=engine.form(p,1n),odd=u%2n?u:v,even=u%2n?v:u;
            put("a",mod(odd,4n)===1n?odd:-odd);put("b",even);
          }else{
            if(p%6n!==1n)throw Error("c and d require p ≡ 1 (mod 6)");
            const [c,d]=engine.form(p,3n);
            put("c",mod(c,3n)===1n?c:-c);put("d",d);
          }
        }
        return memo(name,()=>entries[name]);
      }
      if(name==="ap"&&options.modularForm)return memo(name,()=>exact(modularForms.coefficient(p,options.modularForm,options.traces)));
      if(name==="mfroot")return memo(name,()=>{
        if(!options.modularForm)throw Error("Requires an eigenform from the Modular forms tab");
        const {meta}=modularForms.definition(options.modularForm);
        modularForms.levelCheck(meta,p);
        const ap=symbol("ap").value,eps=modularForms.character(meta.discriminant,p);
        if(ap%p===0n)throw Error("Ineligible · nonordinary prime (p divides a_p)");
        // Use the full comparison workspace. Subsequent arithmetic propagates precision.
        const x=typeof nativeHeckeRoot==="function"?BigInt(nativeHeckeRoot(String(p),String(ap),meta.weight,eps,cap)):
          modularForms.unitRoot(p,ap,meta.weight,eps,cap);
        return known(x,cap);
      });
      if(name==="ap")throw Error("No imported trace ap for this prime");
      throw Error("Unavailable variable "+name);
    };
    function harmonic(m,s,modulus){
      if(m<0n||m>=p||m>25000n||s<1n||s>32n)throw Error("H(n,s) requires 0 ≤ n < p, n ≤ 25,000 and 1 ≤ s ≤ 32");
      let sum=0n;
      for(let first=1n;first<=m;first+=512n){
        const length=Number(m-first+1n>512n?512n:m-first+1n);
        const prod=[1n];
        for(let i=0;i<length;i++)prod.push(prod[i]*(first+BigInt(i))%modulus);
        let back=inv(prod[length],modulus);
        for(let i=length-1;i>=0;i--){
          sum=(sum+pow(back*prod[i]%modulus,s,modulus))%modulus;
          back=back*(first+BigInt(i))%modulus;
        }
      }
      return sum;
    }
    function leg(a){
      const x=pow(a,(p-1n)/2n,p);
      return x===p-1n?-1n:x;
    }
    function sequence(name,n){
      if(n<0n||n>512n)throw Error(name+"(n) direct values require 0 ≤ n ≤ 512");
      if(name==="B"&&n+1n>=p)throw Error("B(n) direct values need n+1 < p");
      const terms=[1n];
      for(let j=1n;j<=n;j++){
        let c=1n,sum=0n,top=name==="B"?j+1n:j;
        for(let k=0n;k<j;k++){
          if(name==="B"||k%2n===0n)sum=(sum+c*terms[Number(k)])%M;
          c=c*(top-k)/(k+1n);
        }
        terms.push(name==="B"?mod(-sum*inv(j+1n,M),M):j%2n?0n:mod(-sum,M));
      }
      return terms[Number(n)];
    }
    let liftedPair;
    function call(name,args){
      const n=args[0],s=args[1],key=name+"("+args.join(",")+")";
      return memo(key,()=>{
        if(name==="Euler2" && args.length===1){
          if(n!==p-3n && n!==2n*p-4n)throw Error("Euler2 takes p-3 or 2*p-4");
          if(!liftedPair)liftedPair=liftedInvariants.eulerPair(p);
          return known(liftedPair[n===p-3n?0:1],2);
        }
        if(name==="Bernoulli2" && args.length===1){
          if(n!==p-3n)throw Error("Bernoulli2 takes p-3");
          return known(liftedInvariants.bernoulli(p),2);
        }
        if(name==="q"&&args.length===1){
          if(n%p===0n)throw Error("q(a) requires p not dividing a");
          return known((pow(n,p-1n,p*M)-1n)/p);
        }
        if(name==="H"&&args.length===2)return known(harmonic(n,s,M));
        if(name==="leg"&&(args.length===1||(args.length===2&&s===p)))return exact(leg(n));
        if(name==="B"&&args.length===1)return known(sequence(name,n));
        if(name==="E"&&args.length===1){
          if(n===p-3n&&n>512n)return symbol("E");
          return known(sequence(name,n));
        }
        if(name==="L"&&args.length===2){
          const D=n*n-4n*s,character=leg(D);
          if(!character||s%p===0n)throw Error("L(P,Q) requires p not dividing Q(P²−4Q)");
          const modulus=p*M;
          const multiply=([a,b],[c,d])=>[mod(a*c-s*b*d,modulus),mod(a*d+b*c+n*b*d,modulus)];
          let result=[1n,0n],base=[0n,1n];
          for(let k=p-character;k>0n;k>>=1n){if(k&1n)result=multiply(result,base);base=multiply(base,base);}
          if(result[1]%p!==0n)throw Error("Lucas divisibility check failed");
          return known(result[1]/p);
        }
        throw Error("Unknown function or arguments for "+name);
      });
    }
    function raw(node){
      const [op,a,b]=node;
      let value;
      if(op==="number")value=a;
      else if(op==="name"||op==="call"){
        const entry=op==="name"?symbol(a):call(a,b.map(raw));
        if(entry.e!==Infinity)throw Error("Function arguments and exponents require exact integers");
        value=entry.value;
      }else if(op==="unary")value=(a==="-"?-1n:1n)*raw(b);
      else {
        const x=raw(a),y=raw(b);
        if(op==="^"){
          if(y<0n||y>1024n)throw Error("Raw exponent is too large or negative");
          const bits=(x<0n?-x:x).toString(2).length;
          if(x!==0n&&x!==1n&&x!==-1n&&(BigInt(bits)-1n)*y>4096n)throw Error("Integer argument is too large");
          value=x**y;
        }else if(op==="/"){
          if(!y||x%y)throw Error("Function arguments and exponents need exact division");
          value=x/y;
        }else value=op==="+"?x+y:op==="-"?x-y:x*y;
      }
      if(value.toString(2).length>4097)throw Error("Integer argument is too large");
      return value;
    }
    function evaluate(node){
      const [op,a,b]=node;
      if(op==="number")return known(a);
      if(op==="name"||op==="call"){
        const x=op==="name"?symbol(a):call(a,b.map(raw));
        return known(x.value,Math.min(cap,x.e));
      }
      if(op==="unary"){
        const x=evaluate(b);
        return known(a==="-"?-x.value:x.value,x.e);
      }
      const x=evaluate(a),v=valuation(x.value,p,x.e);
      if(op==="^"){
        const n=raw(b);
        if(n===0n)return known(1n);
        if(n<0n&&(!x.e||v))throw Error("A negative exponent requires a known modular unit");
        const e=n<0n?x.e:Math.min(cap,x.e+Number((n-1n)*BigInt(v)));
        return known(pow(x.value,n,M),e);
      }
      const y=evaluate(b),w=valuation(y.value,p,y.e);
      if(op==="/"){
        if(!y.e||w)throw Error("Division requires a known modular unit");
        return known(x.value*inv(y.value,M),Math.min(x.e,y.e+v));
      }
      if(op==="*")return known(x.value*y.value,Math.min(cap,x.e+w,y.e+v));
      return known(op==="+"?x.value+y.value:x.value-y.value,Math.min(x.e,y.e));
    }
    return {evaluate,used};
  }
  return {nativePrimeLimit,standaloneCutoffMessage,defaults,parameters,seriesDirect,getSeries,traceTable,expressionContext,valuation,discrepancy,digits,gcd};
})();
