const audit = (() => {
  const version="2.4.0";
  const enc=x=>JSON.stringify(typeof x==="bigint"?String(x):x);
  function script(row,setup){
    if(!row)return "";
    const head=[
      "# Central-Binomial Endpoint Workbench "+version,
      "# Run with sage -python workbench-verify.py",
      "# Uses independent direct references. Large cutoffs can be slow.",
      "from sage.all import ZZ, QQ, binomial, Integers, legendre_symbol, prod",
      "p = ZZ("+enc(row.p)+")",
      "assert p.is_prime(proof=True)"
    ];
    const blocks=[];
    if(row.a)blocks.push(track("A",row.a));
    if(row.b)blocks.push(track("B",row.b));
    const r=row.research;
    if(r?.id==="quarter-fourth"&&r.binomialModP4!==undefined){
      blocks.push([
        "q = (p-1)//4",
        "M = Integers(p**4)",
        "C = M(binomial(2*q,q))",
        "assert ZZ(C) == ZZ("+enc(r.binomialModP4)+")",
        "a = ZZ("+enc(r.gaussComponent)+")",
        "assert a % 4 == 1 and (p-a*a).is_square()",
        "R = M(2*a)",
        "for _ in range(2):",
        "    R -= (R*R-2*a*R+p)/(2*R-2*a)",
        "assert R*R-2*a*R+p == 0",
        "Q = C/(R*legendre_symbol(2,p)*M(2)**((p-1)//2))",
        "assert ZZ(Q) == ZZ("+enc(r.normalizedBinomialModP4)+")",
        "assert ZZ(Q-1) % p**2 == 0",
        "assert (ZZ(Q-1)//p**2) % p == ZZ("+enc(r.thirdDigit)+")",
        "assert (ZZ(Q-1)//p**3) == ZZ("+enc(r.fourthDigit)+")"
      ]);
    }
    if(r?.id==="wolstenholme-digit"){
      blocks.push(["C = Integers(p**4)(binomial(2*p-1,p-1))",
        "assert ZZ(C) == ZZ("+enc(r.binomialModP4)+")"]);
    }
    if(r?.id==="sun-fourth"){
      blocks.push(track("Half",{family:"eighth",m:r.cutoff,sumExponent:4,lastExponent:4,sum:r.halfSumModP4,last:r.lastTermModP4}));
      blocks.push(["delta = ZZ(S - legendre_symbol(2,p))",
        "assert delta % p**2 == 0",
        "assert delta//p**2 % p == ZZ("+enc(r.thirdDigit)+")",
        "assert delta//p**3 == ZZ("+enc(r.fourthDigit)+")"]);
    }
    if(r?.eulerResidue!==undefined){
      blocks.push(["F = Integers(p)","E = legendre_symbol(-1,p)*sum(F(k)**(-2) for k in range(1,p//4+1))/F(4)",
        "assert ZZ(E) == ZZ("+enc(r.eulerResidue)+")"]);
    }
    const form=setup?.modularForm,used=row.compare?.invariants;
    if(form&&used?.ap){
      const def=modularForms.definition(form);
      const lines=["# Modular-form coefficient and ordinary branch","ap = ZZ("+enc(String(used.ap.value))+")"];
      if(form.mode==="eta"){
        lines.push("eta_factors = "+JSON.stringify(def.rows),"offset = sum(d*r for d,r in eta_factors)//24",
          "t = int(p)-offset","if t < 0:","    assert ap == 0","else:",
          "    coeff = [1]+[0]*t","    for d,r in eta_factors:","        for j in range(d,t+1,d):",
          "            for _ in range(r):","                for n in range(t,j-1,-1):","                    coeff[n] -= coeff[n-j]",
          "    assert coeff[t] == ap");
      }
      if(used.mfroot&&def.meta){
        const {weight,level,discriminant}=def.meta;
        lines.push("from sage.all import kronecker_symbol","assert ZZ("+enc(level)+") % p and ap % p",
          "eps = kronecker_symbol("+discriminant+",p)","assert abs(eps) == 1",
          "alpha = ZZ("+enc(String(used.mfroot.value))+")","M_hecke = p**"+used.mfroot.precision,
          "assert alpha % p == ap % p","assert (alpha*(alpha-ap)+eps*pow(p,"+(weight-1)+",M_hecke)) % M_hecke == 0");
      }
      blocks.push(lines);
    }
    if(!blocks.length)return "";
    return [...head,...blocks.flatMap(lines=>["",...lines]),"","print('Exact residue assertions passed.')",""].join("\n");
  }
  function track(label,x){
    const lines=["# "+label,"m = ZZ("+enc(x.m)+")","M = Integers(p**"+x.sumExponent+")"];
    if(x.family==="hyper"){
      const split=(s)=>s.trim()?s.split(",").map(x=>x.trim()):[];
      lines.push("alpha = list(map(QQ, "+JSON.stringify(split(x.series.alpha))+"))",
        "beta = list(map(QQ, "+JSON.stringify(split(x.series.beta))+"))",
        "weights = list(map(QQ, "+JSON.stringify(split(x.series.weight))+"))",
        "z = QQ("+enc(x.series.z.trim())+")","u, S = QQ(1), M(0)",
        "def residue(x):",
        "    x = QQ(x)",
        "    return M(x.numerator())/M(x.denominator())",
        "for k in range(m+1):",
        "    S += residue(u*sum(w*k**i for i,w in enumerate(weights)))",
        "    if k < m:",
        "        u *= z*prod(a+k for a in alpha)/((k+1)*prod(b+k for b in beta))","T = residue(u)");
    }else{
      const power=x.rank||1,d=x.family==="eighth"||x.family==="weighted-eighth"?8:4;
      const weight=x.rank?"((2*k+1)**"+power+"-(2*k)**"+power+")":
        x.family==="weighted-eighth"?"(1-2*k)":"1";
      lines.push("def term(k):","    return (M(binomial(2*k,k))/M("+d+")**k)**"+power,
        "S = sum("+weight+"*term(k) for k in range(m+1))","T = term(m)");
    }
    lines.push("assert ZZ(S) == ZZ("+enc(x.sum)+")");
    if(x.last!==null&&x.last!==undefined)
      lines.push("assert ZZ(T) % p**"+x.lastExponent+" == ZZ("+enc(x.last)+")");
    return lines;
  }
  return {version,script};
})();
