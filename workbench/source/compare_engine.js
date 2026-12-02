const engine=(function createEngine() {
  const routes = {
    eighth: {half:2, "half-3":2, "half+3":2, full:2, "full-3":2},
    quarter: {quarter:3, "three-quarters":3, "two-thirds":3, half:3, full:4},
    "weighted-eighth": {quarter:3, "three-quarters":3, "two-thirds":3, half:3, full:4},
    "power-3": {half:3, "half+3":6, full:6, "full-3":6, "p^2-1":8},
    "power-5": {half:3, "half+3":8, full:8, "full-3":8, "2p-1":8, "2p-4":8,
      "3p-1":8, "p^2-1":8, "p^2-4":8, "2p^2-1":8},
    "power-6": {half:3, full:8, "three-quarters":8, "two-thirds":8},
    "power-7": {half:3, full:8},
    hyper: {custom:8}
  };
  const endpoints = {full:[1,1,0],"full-3":[1,1,3],"2p-1":[2,1,0],
    "2p-4":[2,1,3],"3p-1":[3,1,0],"p^2-1":[1,2,0],"p^2-4":[1,2,3],"2p^2-1":[2,2,0]};
  const fractions = ["quarter","three-quarters","two-thirds"];
  function fail(message){throw new Error(message);}
  function mod(x,m){const r=x%m;return r<0n?r+m:r;}
  function inv(a,m){
    let x=0n,y=1n,b=m;
    for(a=mod(a,m);a!==0n;){const q=b/a;[b,a]=[a,b%a];[x,y]=[y,x-q*y];}
    if(b!==1n)fail("Division by a nonunit");
    return mod(x,m);
  }
  function pow(a,n,m){
    a=n<0n?inv(a,m):mod(a,m); if(n<0n)n=-n;
    let v=1n%m;
    for(;n>0n;n>>=1n){if(n&1n)v=v*a%m;a=a*a%m;}
    return v;
  }
  const sign=n=>n%2n===0n?1n:-1n;
  const rank=f=>f.startsWith("power-")?Number(f.slice(6)):0;
  function prime(p){
    if(p===2n)return true;if(p<2n||p%2n===0n)return false;
    let d=p-1n,s=0;while(d%2n===0n){d/=2n;s++;}
    for(const a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){
      if(a%p===0n)continue;
      let v=pow(a,d,p);
      if(v===1n||v===p-1n)continue;
      let pass=false;
      for(let j=1;j<s;j++){v=v*v%p;if(v===p-1n){pass=true;break;}}
      if(!pass)return false;
    }
    return true;
  }
  function validate(p,assume){
    if(p<(1n<<64n)){if(!prime(p))fail("Composite or below 2");return "Deterministic Miller–Rabin";}
    if(!assume)fail("For p ≥ 2⁶⁴, confirm external primality verification");
    return "Externally verified by caller";
  }
  function cutoff(p,f,c){
    if(p<(f==="eighth"?3n:5n)||p%2n===0n)fail("Ineligible prime");
    const h=(p-1n)/2n;
    if(c==="quarter"||c==="three-quarters"){
      if(p%4n!==1n)fail("Requires p ≡ 1 (mod 4)");
      return (p-1n)/4n*(c==="quarter"?1n:3n);
    }
    if(c==="two-thirds"){
      if(p%6n!==1n)fail("Requires p ≡ 1 (mod 6)");
      return 2n*(p-1n)/3n;
    }
    if(c.startsWith("half")){
      const m=h+({"half-3":-3n,half:0n,"half+3":3n})[c];
      if(m<0n||m>=p)fail("Half offset is outside [0,p−1]");
      return m;
    }
    const [l,d,b]=endpoints[c].map(BigInt);
    if(f!=="eighth"&&(p<=2n*l||b>=h))fail("Prime too small for this endpoint or offset");
    const m=l*p**d-1n-b;
    if(m<0n)fail("Cutoff below zero");
    return m;
  }
  function isqrt(n){
    if(n===0n)return 0n;
    let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
    for(;;){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}
  }
  function sample(n){
    const len=n.toString(2).length, words=new Uint32Array(Math.ceil(len/32));
    const mask=(1n<<BigInt(len))-1n;
    for(;;){globalThis.crypto.getRandomValues(words);let x=0n;
      for(const w of words)x=(x<<32n)|BigInt(w);x&=mask;if(x<n)return x;}
  }
  function form(p,d){
    const e=(p-1n)/2n;
    let root;
    if(d===1n){
      for(let trials=0;;trials++){
        if(trials===256)fail("Nonresidue search failed. Check primality.");
        const t=pow(2n+sample(p-2n),(p-1n)/4n,p);
        if(t*t%p===p-1n){root=t;break;}
      }
    }else{
      let a,c;
      for(let trials=0;;trials++){
        if(trials===256)fail("Cipolla search failed. Check primality.");
        a=sample(p);c=(a*a+d)%p;if(pow(c,e,p)===p-1n)break;
      }
      let x=1n,y=0n;
      for(const bit of ((p+1n)/2n).toString(2)){
        [x,y]=[(x*x+c*y*y)%p,2n*x*y%p];
        if(bit==="1")[x,y]=[(a*x+c*y)%p,(x+a*y)%p];
      }
      if(y!==0n||(x*x+d)%p!==0n)fail("Cipolla root failed");
      root=x;
    }
    let a=p,b=root<p-root?root:p-root;
    while(b*b>p)[a,b]=[b,a%b];
    const c=isqrt((p-b*b)/d);
    if(b*b+d*c*c!==p)fail("Quadratic form verification failed");
    return [b,c];
  }
  function quarterBinomial(p,e,E){
    const [a,b]=form(p,1n), odd=a%2n?a:b, A=mod(odd,4n)===1n?odd:-odd;
    const m=p**BigInt(e), inverse=inv(2n*A,m), q2=(pow(2n,p-1n,m)-1n)/p;
    const c=2n*A-p*inverse-(e===3?p*p*pow(inverse,3n,m):0n);
    let g=1n+p*q2*inv(2n,m);
    if(e===3)g+=p*p*(2n*E-q2*q2)*inv(8n,m);
    return [mod(c*g,m),q2];
  }
  function reflected(p,m,name){
    const q=p-1n-m, M=p*p;
    let lower,delta;
    if(name==="three-quarters"){
      const [binomial,q2]=quarterBinomial(p,2,0n);
      lower=binomial;delta=q2+2n;
    }else{
      const [a,b]=form(p,3n);
      let [t]=[[2n*a,2n*b],[a+3n*b,a-b],[a-3n*b,a+b]].find(x=>x[1]%3n===0n);
      if(mod(t,3n)!==1n)t=-t;
      lower=-t+p*inv(t,M);delta=3n;
    }
    return mod(-(1n+2n*p*delta)*inv((2n*q+1n)*lower,M),M);
  }
  function eighth(p,m){
    const h=(p-1n)/2n,f=p-1n,M=p*p,chi=[1n,7n].includes(p%8n)?1n:-1n;
    let a=h,T=mod(sign(h)*pow(2n,h,M),M),S=chi;
    if(m>h&&f-m<m-h){
      a=f;T=-p;let u=0n,v=1n;
      for(const bit of (p-chi).toString(2)){
        const x=mod(u*(2n*v-6n*u),M),y=mod(v*v-u*u,M);
        [u,v]=bit==="0"?[x,y]:[y,mod(6n*y-x,M)];
      }
      S=chi+u;
    }
    for(let k=a+1n;k<=m;k++){T=mod(T*(2n*k-1n)*inv(4n*k,M),M);S+=T;}
    for(let k=a;k>m;k--){S-=T;T=mod(T*4n*k*inv(2n*k-1n,M),M);}
    return [mod(S,M),mod(T,M)];
  }
  function max(f,c,mode){
    const e=routes[f]?.[c];
    if(!e)fail("This family and cutoff are unavailable");
    if(c==="half"&&mode!=="pair"){
      if(rank(f))return Math.min(8,rank(f)+3);
      if(f!=="eighth")return 4;
    }
    if(mode==="mixed")fail("Mixed precision is available at exact Half for telescoping families");
    return e;
  }
  function evaluate(p,f,c,e,mode,E){
    if(!["pair","mixed","sum"].includes(mode)||!Number.isInteger(e)||e<1||e>max(f,c,mode))
      fail("Precision exceeds this route's ceiling");
    const m=cutoff(p,f,c), M=p**BigInt(e), r=rank(f), R=BigInt(r);
    let lastE=mode==="sum"?0:e,T,S;
    if(mode==="mixed")lastE=Math.min(3,e);
    if(c==="quarter"&&e===3&&typeof E!=="bigint")fail("Supply E_(p−3) mod p for lower quarter at p³");
    if(f==="eighth"){
      [S,T]=eighth(p,m);S%=M;T%=M;
    }else if(c==="half"){
      const power=r?R:1n, u=Math.max(lastE,e-Number(power),0);
      if(u===0){S=0n;T=0n;}
      else{
        const U=p**BigInt(u);
        let unit=sign(m)*pow(4n,m,U);
        if(f==="weighted-eighth")unit=unit*pow(2n,-m,U)%U;
        T=pow(unit,power,U);S=p**power*T%M;
      }
    }else if(!r){
      const D=f==="quarter"?4n:8n;
      if(c==="full")T=mod(p*inv(2n*p-1n,M)*pow(D,-m,M),M);
      else if(c==="quarter")T=quarterBinomial(p,e===3?3:2,E??0n)[0]*pow(D,-m,M)%M;
      else T=e===1?0n:p*(reflected(p,m,c)*pow(D,-m,M/p)%(M/p));
      S=(2n*m+1n)*T%M;
    }else{
      const upper=fractions.includes(c), after=c==="half+3";
      const depth=upper||after?1:endpoints[c][1];
      if(e<=r*depth){S=0n;T=0n;}
      else{
        const scale=p**BigInt(r*depth), U=M/scale;let unit;
        if(upper)unit=reflected(p,m,c)*pow(4n,-m,U)%U;
        else if(after){
          const h=(p-1n)/2n;
          let num=sign(h)*pow(4n,h,U), den=p+1n;
          for(let k=h+2n;k<=m;k++){num*=2n*k-1n;den*=2n*k;}
          unit=num*inv(den,U);
        }else{
          const [l,,b]=endpoints[c].map(BigInt), full=m+b;
          let num=l*([0n,1n,3n,10n][Number(l)])*pow(4n,-full,U),den=2n*full+1n;
          for(let k=m+1n;k<=full;k++){num*=2n*k;den*=2n*k-1n;}
          unit=num*inv(den,U);
        }
        const t=pow(unit,R,U);T=scale*t;S=scale*(pow(2n*m+1n,R,U)*t%U);
      }
    }
    return {m,sum:S,last:lastE?mod(T,p**BigInt(lastE)):null,sumExponent:e,lastExponent:lastE,
      method:c==="quarter"&&e===3?"Cosgrave–Dilcher with supplied Euler residue":
        f==="eighth"?"Sun anchors and ratio steps":fractions.includes(c)?"Quadratic form and binomial congruence":
        "Binomial congruence and telescoping"};
  }
  const eulerLimit=10000000n, quarterSweepLimit=100000000n;
  function euler(p,largeQuarter=false){
    const limit=largeQuarter?quarterSweepLimit:eulerLimit;
    if(p%2n===0n||p<5n||p>limit)fail("Direct Euler calculation requires an odd prime with 5 ≤ p ≤ "+limit);
    const prime=Number(p), quarter=Math.floor(prime/4);
    let a=1,b=0,c=0;
    const reciprocal=1/prime;
    function reduce(value){
      // Inputs and quotient products are exact integers below 2^53.
      // The quotient fits in a signed 32-bit integer and can be off by at most one.
      const estimate=(value*reciprocal)|0;
      const residue=value-estimate*prime;
      return residue<0?residue+prime:residue>=prime?residue-prime:residue;
    }
    for(let k=1;k<=quarter;k++){
      c=reduce(k*c+b);
      b=reduce(k*b+a);
      a=reduce(k*a);
    }
    const u=inv(BigInt(a),p),H=BigInt(b)*u%p;
    // Undo the Legendre sign in Lehmer's quarter harmonic-sum formula.
    return mod(sign((p-1n)/2n)*(H*H-2n*BigInt(c)*u)*inv(4n,p),p);
  }
  function direct(p,f,m,e){
    if(m>2000n)fail("Direct reference is limited to 2,001 summands");
    const M=p**BigInt(e), r=rank(f), D=f==="quarter"||r?4n:8n,
      step=pow(D,-BigInt(r||1),M);
    let bin=1n,g=1n,S=0n,T=1n;
    for(let k=0n;k<=m;k++){
      const W=r?(2n*k+1n)**BigInt(r)-(2n*k)**BigInt(r):f==="weighted-eighth"?1n-2n*k:1n;
      T=pow(bin,BigInt(r||1),M)*g%M;S=mod(S+W*T,M);
      bin=bin*(4n*k+2n)/(k+1n);g=g*step%M;
    }
    return [S,T];
  }
  return {routes,rank,mod,inv,pow,prime,validate,cutoff,max,evaluate,euler,quarterSweepLimit,direct,form,isqrt,eulerLimit};
})();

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

// Direct Euler and Bernoulli lifts. All returned arithmetic values have precision p^2.
const liftedInvariants = (() => {
  const warning = "E supplies one digit modulo p. A higher comparison digit needs an arithmetic lift, such as Euler2(p-3).";
  function checkPrime(p) {
    if (p < 5n || p > 10000000n) throw Error("The direct two-digit reference requires 5 ≤ p ≤ 10,000,000");
  }
  function eulerPair(p) {
    checkPrime(p);
    const modulus = p*p;
    let first = 0n, second = 0n;
    for (let j = 0n; j < p; j++) {
      const x = 2n*j + 1n;
      if (x === p) continue;
      const u = engine.pow(x, p-3n, modulus);
      const t = u*x % modulus;
      const v = t*t % modulus;
      if (j % 2n) { first -= u; second -= v; }
      else { first += u; second += v; }
    }
    return [engine.mod(first, modulus), engine.mod(second, modulus)];
  }
  function bernoulli(p) {
    checkPrime(p);
    if (p === 5n) return engine.inv(6n, 25n);
    const modulus = p**3n;
    let sum = 0n;
    for (let k = 1n; k < p; k++) sum += engine.pow(k, p-3n, modulus);
    const remainder = sum % modulus;
    if (remainder % p) throw Error("Bernoulli power sum failed the divisibility check");
    return remainder / p;
  }
  return {eulerPair, bernoulli, warning};
})();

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

// The executable evaluates this bridge with the same arithmetic and parser
// as the browser. The setup and native residues cross the boundary as data.
let headlessSetup, headlessParsed;

function prepareHeadlessSetup(raw){
  const c=JSON.parse(raw);
  c.type??="none";
  c.shiftA??=0;
  c.shiftB??=0;
  if(c.a?.family==="hyper")c.a.cut??="custom";
  if(c.b?.family==="hyper")c.b.cut??="custom";
  c.direct=c.type==="direct";
  if(c.type!=="query")c.b=null;
  headlessSetup=experiments.validateQuerySetup(c);
  if(c.modularForm?.mode==="eta"){
    const {rows}=modularForms.definition(c.modularForm);
    c.traces=JSON.parse(nativeEtaPrimes(JSON.stringify({factors:rows,bound:c.modularForm.bound})));
  }
  headlessParsed=c.type==="none"?null:[experiments.parseExpr(c.left),experiments.parseExpr(c.right)];
}

function evaluateHeadlessPrime(value,native){
  const p=BigInt(value);
  let row;
  try{
    row=experiments.runPrime(p,headlessSetup,headlessParsed,native,"Segmented sieve (exact)");
  }catch(error){
    row=experiments.failedRow(p,error);
  }
  return JSON.stringify(row,(_,cell)=>typeof cell==="bigint"?String(cell):cell);
}
