const research = (() => {
  const cases = [
    {
      id: "euler-windows", title: "Rare Euler residues",
      question: "How often is the centered Euler residue at most K in absolute value?",
      detail: "Sample all eligible primes in your ranges, then compare the hit count with a uniform-residue heuristic. Set K = 0 to count Euler zeros. Lehmer’s quarter harmonic sum works in both odd prime classes with a sign correction. Choose All to test both classes or filter to p ≡ 1 (mod 4) to match the lower-quarter lift sample.",
      citation: "Meštrović (2014), §3 · Euler residues and near misses",
      url: "https://doi.org/10.1090/S0025-5718-2014-02814-7",
      primes: "101..1009", filter: "", threshold: 10, limit: engine.eulerLimit
    },
    {
      id: "wolstenholme-digit", title: "The next Wolstenholme digit",
      question: "Does the fourth unit digit vanish at a candidate prime?",
      detail: "Recover the fourth digit of C(2p−1,p−1), then lift the weighted cube Full sum to p⁷ as a cross-check. The known Wolstenholme primes are positive controls. Starting the executable also enables the block-product reference on large primes.",
      citation: "McIntosh & Roettger (2007) · Wolstenholme-prime search",
      url: "https://doi.org/10.1090/S0025-5718-07-01955-2",
      primes: "5, 7, 13, 149, 16843, 2124679", limit: 5000000n
    },
    {
      id: "quarter-fourth", title: "Does the quarter correction stay zero?",
      question: "At Euler-zero primes, does the normalized lower-quarter binomial stay 1 modulo p⁴?",
      detail: "Remove the Gaussian and geometric factors from the lower-quarter binomial, then inspect digit 4. Cosgrave–Dilcher’s formula explains agreement through p³ when E = 0. The sweep screens for Euler zeros first. The exact lower-quarter binomial requires the integer (p−1)/4, so this lift applies to p ≡ 1 (mod 4). Use Rare Euler residues to test the Euler-zero condition in either class.",
      citation: "Cosgrave & Dilcher (2010), Theorem 3 · Lower-quarter lift",
      url: "https://doi.org/10.4064/aa142-2-1",
      primes: "13, 149, 241, 2946901", filter: "4", requiresOneModFour: true, limit: engine.quarterSweepLimit
    },
    {
      id: "sun-fourth", title: "Does Sun’s Half congruence lift again?",
      question: "When E = 0, does the unweighted Half sum stay equal to (2/p) modulo p⁴?",
      detail: "Compute the entire Half prefix independently with a modular term recurrence. The preset checks Sun’s p³ formula with (−2/p) on the Euler correction, then measures the additional digit. Select All for both odd prime classes. The p = 13 row is a nonzero-E control.",
      citation: "Sun (2011), Theorem 1.2, Eq. (1.6) · Unweighted Half sum",
      url: "https://arxiv.org/abs/1001.4453",
      primes: "13, 149, 241, 2946901", filter: "4", limit: 5000000n
    }
  ];
  const byId = Object.fromEntries(cases.map(item => [item.id, item]));
  const nativeLimits={"quarter-fourth":1000000000n,"euler-windows":1000000000n,
    "wolstenholme-digit":1100000000n,"sun-fourth":500000000n};
  const {mod, inv, pow} = engine;
  const chi = p => [1n,7n].includes(p%8n) ? 1n : -1n;
  const minusTwo = p => p%4n===1n ? chi(p) : -chi(p);
  const center = (a,p) => 2n*a>p ? a-p : a;
  const abs = n => n<0n ? -n : n;
  function quotientDigit(value,p,knownExponent){
    const scale=p**BigInt(knownExponent);
    if(value%scale)throw Error("Published lower-precision check failed");
    return mod(value/scale,p);
  }
  function binomialQuarter(p,q){
    const M=p**4n;
    let top=1n,bottom=1n;
    for(let k=1n;k<=q;k++){ top=top*(q+k)%M;bottom=bottom*k%M; }
    return top*inv(bottom,M)%M;
  }
  function wolstenholme(p){
    const M=p**4n,h=(p-1n)/2n;
    let top=1n,bottom=1n;
    for(let k=1n;k<=h;k++){top=top*(p+k)*(2n*p-k)%M;bottom=bottom*k*(p-k)%M;}
    return top*inv(bottom,M)%M;
  }
  function halfSummation(p,M){
    const h=(p-1n)/2n, width=4096n;
    let sum=1n,term=1n;
    for(let first=1n;first<=h;first+=width){
      const size=Number(h-first+1n<width?h-first+1n:width);
      const inverse=new Array(size+1);inverse[0]=1n;
      for(let j=0;j<size;j++)
        inverse[j+1]=inverse[j]*4n*(first+BigInt(j))%M;
      let back=inv(inverse[size],M);
      for(let j=size-1;j>=0;j--){
        const q=back*inverse[j]%M;
        back=back*4n*(first+BigInt(j))%M;
        inverse[j]=q;
      }
      for(let j=0;j<size;j++){
        term=term*(2n*(first+BigInt(j))-1n)*inverse[j]%M;
        sum=(sum+term)%M;
      }
    }
    return {sum,term};
  }
  function liftStatus(euler,difference,p){
    if(euler!==0n){
      const digit=quotientDigit(difference,p,2);
      if(!digit)throw Error("Euler-control check failed");
      return {status:"Control",note:"First difference at digit 3"};
    }
    const digit=quotientDigit(difference,p,3);
    return {status:digit?"Counterexample":"Survives",note:"Fourth digit "+digit};
  }
  function run(p,setup,native,nativeActive=false){
    const item=byId[setup.research];
    if(!item)throw Error("Unknown research experiment");
    if(setup.filter&&p%BigInt(setup.filter)!==1n)return {p,status:"Filtered"};
    const primality=engine.validate(p,setup.assume);
    if(item.requiresOneModFour&&p%4n!==1n)throw Error("Requires p ≡ 1 (mod 4) for the exact lower-quarter binomial");
    const limit=nativeActive?nativeLimits[item.id]:item.limit;
    if(p<5n||p>limit)throw Error("Requires 5 ≤ p ≤ "+limit+" for this experiment");
    if(native?.error)throw Error(native.error);
    const start=performance.now(),h=(p-1n)/2n,q=(p-1n)/4n,M=p**4n;
    const source=item.citation;
    const measured=()=>native ? {milliseconds:native.milliseconds,timingSource:"Native"} :
      {milliseconds:performance.now()-start,timingSource:"Browser"};
    let fields,note,status;
    const method=native?.method??"JavaScript linear reference";
    let researchComparison;
    if(item.id==="euler-windows"){
      const E=native?BigInt(native.euler):engine.euler(p), signed=center(E,p), limit=BigInt(setup.threshold);
      const hit=abs(signed)<=limit;
      const weight=Number(2n*limit+1n<p?2n*limit+1n:p)/Number(p);
      status=hit?"Hit":"Outside window";note="Centered E = "+signed;
      fields={cutoff:q,eulerResidue:E,centeredResidue:signed,threshold:limit,uniformHitProbability:weight};
    }else if(item.id==="wolstenholme-digit"){
      const B=native?BigInt(native.binomial):wolstenholme(p),digit=quotientDigit(B-1n,p,3);
      researchComparison=lab.discrepancy(B,1n,p,4);
      const e7=p**7n,m=p-1n;
      const sum=p**3n*pow(B*pow(4n,-m,M),3n,M)%e7;
      const last=sum*inv((2n*m+1n)**3n,e7)%e7;
      const known=engine.evaluate(p,"power-3","full",6,"pair");
      if(sum%p**6n!==known.sum||last%p**6n!==known.last)throw Error("Fast cube projection mismatch");
      status=digit===0n?"Zero digit":"Nonzero digit";note="(B−1)/p³ mod p = "+digit;
      fields={cutoff:m,binomialModP4:B,wolstenholmeDigit:digit,weightedCubeSumModP7:sum,
        weightedCubeLastTermModP7:last,fastCubeCheck:"Matched modulo p^6"};
    }else{
      const E=native?BigInt(native.euler):engine.euler(p,item.id==="quarter-fourth");
      if(item.id==="quarter-fourth"){
        const predicted=mod(E*inv(4n,p),p);
        if(E!==0n&&!setup.quarterFull){
          return {p,status:"Control",note:"Nonzero Euler residue · screened out",primality,
            research:{id:item.id,source,method,cutoff:q,eulerResidue:E,predictedThirdDigit:predicted},
            ...measured()};
        }
        const C=native?BigInt(native.binomial):binomialQuarter(p,q);
        const a=center(mod(C*inv(2n,p),p),p);
        if(mod(a,4n)!==1n||a*a>=p)throw Error("Gauss component check failed");
        // Lift the unit root of X²−2aX+p starting at 2a mod p.
        let root=2n*a;
        for(let i=0;i<2;i++)root=mod(root-(root*root-2n*a*root+p)*inv(2n*root-2n*a,M),M);
        if(mod(root*root-2n*a*root+p,M))throw Error("Unit root check failed");
        const Q=mod(C*inv(root*chi(p)*pow(2n,h,M),M),M);
        const delta=mod(Q-1n,M);
        researchComparison=lab.discrepancy(Q,1n,p,4);
        if(quotientDigit(delta,p,2)!==predicted)throw Error("Cosgrave–Dilcher check failed");
        const fast=engine.evaluate(p,"quarter","quarter",3,"pair",E);
        if(C*pow(4n,-q,p**3n)%p**3n!==fast.last)throw Error("Fast quarter projection mismatch");
        ({status,note}=liftStatus(E,delta,p));
        fields={cutoff:q,eulerResidue:E,binomialModP4:C,gaussComponent:a,unitRootModP4:root,
          normalizedBinomialModP4:Q,thirdDigit:predicted,fourthDigit:delta/p**3n,reference:"Cosgrave–Dilcher matched modulo p^3"};
      }else{
        const {sum,term}=native?{sum:BigInt(native.series.sum),term:BigInt(native.series.last)}:halfSummation(p,M);
        researchComparison=lab.discrepancy(sum,chi(p),p,4);
        const delta=mod(sum-chi(p),M), predicted=mod(minusTwo(p)*E*inv(4n,p),p);
        if(quotientDigit(delta,p,2)!==predicted)throw Error("Sun check failed");
        ({status,note}=liftStatus(E,delta,p));
        fields={cutoff:h,eulerResidue:E,halfSumModP4:sum,lastTermModP4:term,legendreTwo:chi(p),legendreMinusTwo:minusTwo(p),
          thirdDigit:predicted,fourthDigit:delta/p**3n,reference:"Sun matched modulo p^3"};
      }
    }
    return {p,status,note,primality,research:{id:item.id,source,method,...fields},researchComparison,...measured()};
  }
  function aggregate(rows,id){
    if(id!=="euler-windows")return "";
    const eligible=rows.filter(r=>r.research);
    if(!eligible.length)return "";
    const observed=eligible.filter(r=>r.status==="Hit").length,
      expected=eligible.reduce((sum,r)=>sum+r.research.uniformHitProbability,0);
    return observed+" / "+eligible.length+" hits · uniform model expectation "+expected.toFixed(3);
  }
  return {cases,byId,run,aggregate,nativeLimits};
})();
