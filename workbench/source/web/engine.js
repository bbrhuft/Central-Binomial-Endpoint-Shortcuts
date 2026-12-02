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
