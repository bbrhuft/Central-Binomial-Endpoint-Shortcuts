const report = (() => {
  const special={"\\":"\\textbackslash{}","{":"\\{","}":"\\}","%":"\\%","_":"\\_","#":"\\#","$":"\\$","&":"\\&","~":"\\textasciitilde{}","^":"\\textasciicircum{}","−":"-","–":"--","—":"---","χ":"\\ensuremath{\\chi}","≡":"\\ensuremath{\\equiv}","≤":"\\ensuremath{\\le}","≥":"\\ensuremath{\\ge}","·":" / ","×":"\\ensuremath{\\times}","²":"\\ensuremath{{}^{2}}","³":"\\ensuremath{{}^{3}}","⁴":"\\ensuremath{{}^{4}}","⁵":"\\ensuremath{{}^{5}}","⁶":"\\ensuremath{{}^{6}}","⁷":"\\ensuremath{{}^{7}}","⁸":"\\ensuremath{{}^{8}}","ₚ":"\\ensuremath{{}_p}","’":"'","‘":"'","“":"\x60\x60","”":"''","…":"\\ldots{}"};
  function safe(x){
    return [...String(x??"")].map(c=>special[c]??(/[\r\n\t]/.test(c)?" ":c>=" "&&c.codePointAt(0)<=255?c:"[U+"+c.codePointAt(0).toString(16).toUpperCase()+"]")).join("");
  }
  const exact=n=>safe(n).replace(/([0-9]{10})(?=[0-9])/g,"$1\\allowbreak{}");
  const symbol={p:"p",m:"m_A",m2:"m_B",r:"r_A",r2:"r_B",S:"S_A",S2:"S_B",T:"T_A",T2:"T_B",chi:"\\chi",ap:"a_p",mfroot:"\\alpha_p",R:"R",E:"E_{p-3}"};
  function render(a,parent=0){
    const [op,u,v]=a;
    const parens=s=>"\\left("+s+"\\right)";
    if(op==="number")return String(u);
    if(op==="name")return symbol[u]??"\\mathrm{"+safe(u)+"}";
    if(op==="call"){
      const args=v.map(t=>render(t));
      if(u==="leg"&&args.length===2)return "\\left(\\frac{"+args[0]+"}{"+args[1]+"}\\right)";
      if(["Euler2","Bernoulli2","E","B"].includes(u)&&args.length===1)
        return (u[0]==="B"?"B":"E")+"_{"+args[0]+"}"+(u.endsWith("2")?"^{[2]}":"");
      if(u==="q"&&args.length===1)return "q_p"+parens(args[0]);
      return "\\operatorname{"+safe(u)+"}\\!"+parens(args.join(","));
    }
    if(op==="/")return "\\frac{"+render(u)+"}{"+render(v)+"}";
    if(op==="^")return "{"+render(u,4)+"}^{"+render(v)+"}";
    if(op==="unary"){
      const value=u+render(v,3);return parent>2?parens(value):value;
    }
    const prec=op==="*"?2:1;
    const value=render(u,prec)+(op==="*"?"\\,\\cdot\\,":op)+render(v,op==="-"?prec+1:prec);
    return parent>prec?parens(value):value;
  }
  const parse=s=>render(experiments.parseExpr(s).root);
  const cuts={quarter:"(p-1)/4","three-quarters":"3(p-1)/4","two-thirds":"2(p-1)/3",half:"(p-1)/2","half-3":"(p-1)/2-3","half+3":"(p-1)/2+3",full:"p-1","full-3":"p-4","2p-1":"2p-1","2p-4":"2p-4","3p-1":"3p-1","p^2-1":"p^2-1","p^2-4":"p^2-4","2p^2-1":"2p^2-1"};
  function track(route,name){
    const s=route.series,list=t=>t.trim()?t.split(",").map(parse):[];
    let term,weight="1",cut=cuts[route.cut],extra="";
    if(route.family==="hyper"){
      const factors=t=>list(t).map(x=>"\\left("+x+"\\right)_k").join("");
      const z=parse(s.z);
      term=(z==="1"?"":"\\left("+z+"\\right)^k")+"\\frac{"+(factors(s.alpha)||"1")+"}{k!"+factors(s.beta)+"}";
      weight=list(s.weight).flatMap((v,i)=>v==="0"?[]:[(v==="1"&&i?"":v)+(i===0?"":i===1?"k":"k^{"+i+"}")]).join("+").replaceAll("+-","-")||"0";
      cut=s.cutoff.includes("/")?"\\left\\lfloor (p-1)"+parse(s.cutoff)+"\\right\\rfloor":parse(s.cutoff);
    }else{
      const rank=engine.rank(route.family),den=["eighth","weighted-eighth"].includes(route.family)?8:4;
      term="\\left(\\binom{2k}{k}/"+den+"^k\\right)"+(rank?"^{"+rank+"}":"");
      if(rank){weight="(2k+1)^{"+rank+"}-(2k)^{"+rank+"}";extra=",\\quad r_"+name+"="+rank;}
      if(route.family==="weighted-eighth")weight="1-2k";
    }
    return "\\paragraph{Evaluation "+name+".} Requested exponent "+route.exponent+", output "+safe(route.mode)+".\n"+
      "\\[m_"+name+"="+cut+extra+",\\qquad u_k="+term+",\\qquad P(k)="+weight+".\\]\n"+
      "\\[ S_"+name+"=\\sum_{k=0}^{m_"+name+"}P(k)u_k,\\qquad T_"+name+"=u_{m_"+name+"}.\\]";
  }
  function sourceKeys(c,rows){
    const keys=new Set();
    function add(...ks){ks.forEach(k=>keys.add(k));}
    if(c.modularForm?.kind==="kilbourn")add("LMFDB8","Kilbourn2006");
    if(c.modularForm?.kind==="delta")add("LMFDBDelta");
    if(c.modularForm?.mode==="eta")add("DLMFeta");
    if(c.research){
      if(c.research==="wolstenholme-digit")add("Wolstenholme1862","McIntoshRoettger2007");
      else if(c.research==="sun-fourth")add("Sun2011","Lehmer1938");
      else if(c.research==="quarter-fourth")add("CosgraveDilcher2010","ChowlaDworkEvans1986","Lehmer1938","Mestrovic2014");
      else add("Mestrovic2014","Lehmer1938");
    }else for(const route of [c.a,c.type==="query"?c.b:null].filter(Boolean)){
      const cut=route.cut;
      if(route.family==="hyper")continue;
      if(route.family==="eighth"){add("Sun2011");if(cut.startsWith("full")||cut==="half+3")add("Sun2010");}
      else if(cut==="quarter"||cut==="three-quarters")add("ChowlaDworkEvans1986","CosgraveDilcher2010");
      else if(cut==="two-thirds")add("Yeung1989","CosgraveDilcher2010");
      else if(cut.startsWith("half"))add("Morley1895");
      else add("Wolstenholme1862","Mestrovic2012");
      if(["two-thirds","three-quarters"].includes(cut))add("Lehmer1938","Wolstenholme1862");
    }
    if(rows.some(r=>[r.a?.method,r.b?.method,r.research?.method].some(m=>/BGS|block product/i.test(m??""))))add("BostanGaudrySchost2007");
    if(workspace.bauerTail(c))add("SunBauer2012");
    if(workspace.sunHalf(c))add("Sun2011");
    if(workspace.quarterTheorem(c))add("EndpointR3","CosgraveDilcher2010","ZHSun2008");
    if(/\b(?:Euler2|Bernoulli2|E|B)\b/.test([c.left,c.right].join(" ")))add("ZHSun2008");
    const aliases={"arxiv.org/abs/0909.5648":"Sun2010","arxiv.org/abs/1001.4453":"Sun2011","arxiv.org/abs/1403.5232":"LongRamakrishna2016",
      "arxiv.org/abs/2109.09877":"MaoSun2026","arxiv.org/abs/2010.13638":"WangHu2023","dml.cz/handle/10338.dmlcz/142040":"Mestrovic2012","jstor.org/stable/1967516":"Morley1895"};
    for(const url of safeLinks(c)){
      for(const [suffix,key] of Object.entries(aliases))if(url.endsWith(suffix))add(key);
      for(const [key,entry] of Object.entries(bibliography))if(entry.includes("{"+url+"}")||url.startsWith("https://doi.org/")&&entry.includes("{"+url.slice(16)+"}"))add(key);
    }
    return [...keys].sort();
  }
  function safeLinks(c){return Array.isArray(c.provenance?.sources)?c.provenance.sources.filter(u=>typeof u==="string"&&/^https?:\/\//.test(u)):[];}
  function researchStatement(c){
    const q={
      "quarter-fourth":"For $p=4m+1$ with $p\\mid E_{p-3}$, test $N_p\\equiv1\\pmod{p^4}$, where $N_p=\\binom{2m}{m}/(R\\chi 2^{(p-1)/2})$. The code screens for Euler zeros; control rows can lack the full binomial.",
      "sun-fourth":"At $m=(p-1)/2$ test whether $\\sum_{k=0}^{m}\\binom{2k}{k}/8^k\\equiv\\chi\\pmod{p^4}$ at Euler-zero primes. Nonzero Euler residues serve as controls.",
      "wolstenholme-digit":"With $m=p-1$, test $\\binom{2p-1}{p-1}\\equiv1\\pmod{p^4}$ and inspect the cubic coefficient in the binomial.",
      "euler-windows":"Count primes whose centered $E_{p-3}\\bmod p$ has absolute value at most "+safe(c.threshold)+"."
    };
    return q[c.research];
  }
  function document(c,rows,manifest={},fit=null){
    const keys=sourceKeys(c,rows);
    if(fit)keys.push("FinckePohst1985","LenstraLenstraLovasz1982");
    const bibs=keys.map(k=>bibliography[k]).filter(Boolean);
    const text=["% Build: pdflatex FILE; bibtex FILE (without .tex); pdflatex FILE twice.",
      ...(bibs.length?["\\begin{filecontents*}[overwrite]{\\jobname-sources.bib}",...bibs,"\\end{filecontents*}"]:[]),
      "\\documentclass[10pt]{article}","\\usepackage[T1]{fontenc}","\\usepackage{lmodern}","\\usepackage[utf8]{inputenc}","\\usepackage{amsmath,amssymb,hyperref}",
      "\\usepackage[margin=22mm]{geometry}","\\setlength{\\emergencystretch}{3em}","\\begin{document}",
      "\\section*{"+safe(c.title??"Central-binomial endpoint experiment")+"}","Finite-sample computational experiment. The evidence below covers the recorded primes and common precision of each row.",
      "\\subsection*{Tested statement}"];
    if(c.research)text.push(researchStatement(c));
    else{
      text.push(track(c.a,"A"));
      if(c.type==="query")text.push(track(c.b,"B"));
      if(c.type==="direct")text.push("Evaluation B is a direct summation at the inclusive cutoff of A.");
      if(c.type!=="none"){
        const expression=(s,j)=>j?"\\frac{"+parse(s)+"}{p^{"+j+"}}":parse(s);
        text.push("\\[ L="+expression(c.left,c.shiftA)+",\\qquad U="+expression(c.right,c.shiftB)+".\\]",
          "Test $L\\equiv U\\pmod{p^e}$ with the common exponent $e$ available at each prime. The recorded discrepancy is $L-U$.");
      }else text.push("This setup requests the residues of evaluation A.");
    }
    if(workspace.normalizedQuarter(c)||/\b(chi|R|Euler2|Bernoulli2|E)\b/.test((c.left??"")+" "+(c.right??""))||c.research){
      text.push("Here $\\chi=(2/p)$ and $E$ denotes $E_{p-3}\\bmod p$ with $E_2=-1$. The superscript $[2]$ denotes the two-digit Euler2 or Bernoulli2 residue modulo $p^2$. When used for $p\\equiv1\\pmod4$, $R$ is the unit root of $X^2-2aX+p$ with $p=a^2+b^2$ and $a\\equiv1\\pmod4$.");
    }
    if(workspace.normalizedQuarter(c))text.push("The left normalized quantity is $N_p=\\binom{2q}{q}/(R\\chi 2^{(p-1)/2})$ with $q=(p-1)/4$. Its displayed digits are those of its unsigned canonical residue.");
    const valid=rows.filter(r=>discovery.rowComparison(r)&&r.spotCheck?.passed!==false&&r.status!=="Audit mismatch");
    const eq=valid.filter(r=>!discovery.rowComparison(r).valuationExact).length;
    const tally=values=>{const counts=new Map();for(const v of values)counts.set(v,(counts.get(v)||0)+1);return [...counts].map(([k,n])=>safe(k)+" ("+n+")").join(", ");};
    const methods=new Set(rows.flatMap(r=>[r.a?.method,r.b?.method,r.research?.method]).filter(Boolean));
    const certs=new Set(rows.map(r=>r.primality).filter(Boolean));
    text.push("\\subsection*{Sample and provenance}",
      "Requested primes or inclusive intervals: "+exact(c.primes).replace(/([,;])/g,"$1\\allowbreak{}")+".",
      c.filter?"Filter: $p\\equiv1\\pmod{"+safe(c.filter)+"}$.":"User prime filter: all classes. Individual routes retain their eligibility conditions.",
      "Run state: "+safe(manifest.state??"unrecorded")+". Backend: "+safe(manifest.backend??"unrecorded")+". Run engine: "+safe(manifest.engineVersion??"unrecorded")+". Exporter: "+safe(audit.version)+".",
      "Retained rows: "+rows.length+". Status counts: "+tally(rows.map(r=>r.status))+".");
    if(manifest.startedAt||manifest.finishedAt)text.push("Run timestamps: "+safe(manifest.startedAt??"unrecorded")+" to "+safe(manifest.finishedAt??"unrecorded")+".");
    if(manifest.setupSha256)text.push("Native setup SHA-256: "+safe(manifest.setupSha256)+".");
    if(manifest.hitsOnly)text.push("Hits-only journal. The retained rows are selected outcomes. Native counts: "+safe(manifest.evaluated??"unknown")+" evaluated and "+safe(manifest.testable??"unknown")+" testable for the journal threshold "+safe(manifest.minValuation??0)+".");
    if(manifest.state!=="completed")text.push("Partial or unconfirmed coverage. All statements below concern the retained rows.");
    if(c.type!=="none"||valid.length)text.push(valid.length+" usable comparisons: "+eq+" agree through their common precision and "+(valid.length-eq)+" differ. Common exponents (number of rows): "+(tally(valid.map(r=>discovery.rowComparison(r).precision))||"none")+".");
    if(methods.size)text.push("Recorded evaluation methods: "+[...methods].map(safe).join(", ")+".");
    if(certs.size)text.push("Recorded primality methods: "+[...certs].map(safe).join(", ")+".");
    const checks=rows.filter(r=>r.spotCheck);text.push("Direct spot-checks: "+checks.filter(r=>r.spotCheck.passed).length+" passed out of "+checks.length+" attempted.");
    if(c.modularForm){
      const f=c.modularForm,{meta,rows:eta,name}=modularForms.definition(f);
      text.push("\\subsection*{Modular form and Fourier coefficients}",safe(name)+".");
      if(eta){
        const factors=eta.map(([d,r])=>"\\eta("+(d===1?"":d)+"\\tau)^{"+r+"}").join("\\,")||"1";
        text.push("\\[f(\\tau)="+factors+",\\qquad q=e^{2\\pi i\\tau}.\\]");
      }
      if(f.mode==="eta")text.push("Exact Fourier coefficients generated through $q^{"+f.bound+"}$ inclusive by sparse Euler and Jacobi series multiplication.");
      else text.push("Supplied prime coefficients from "+safe(c.traceName||"the saved setup")+".");
      if(meta){
        text.push("Level $N="+safe(meta.level)+"$, weight $k="+meta.weight+"$, "+
          (meta.discriminant===1?"trivial character.":"quadratic character $\\varepsilon(p)=\\left(\\frac{"+meta.discriminant+"}{p}\\right)$ (Kronecker symbol)."));
        text.push("Eigenform identification: "+safe(meta.source).replaceAll("/","/\\allowbreak{}")+".");
        if(/\bmfroot\b/.test((c.left||"")+" "+(c.right||""))){
          text.push("At $p\\nmid N a_p$, the ordinary root is specified by",
            "\\[\\alpha_p^2-a_p\\alpha_p+\\varepsilon(p)p^{k-1}=0,\\qquad \\alpha_p\\equiv a_p\\pmod p.\\]",
            "Hensel lifting supplies up to eight digits. The comparison uses the common precision recorded for each row.");
        }
      }else text.push("Formal coefficient data. Eigenform identification was not asserted.");
    }
    if(!c.modularForm&&(c.traceName||c.traces))text.push("Imported trace table: "+safe(c.traceName||"embedded in setup")+" ("+Object.keys(c.traces??{}).length+" entries). The result JSON preserves the input table.");
    if(c.provenance?.literature)text.push((c.provenance.adapted?"Background from the parent setup; the tested formula was edited. ":"Experiment source note: ")+safe(c.provenance.literature));
    if(safeLinks(c).length)text.push("Setup source links: "+safeLinks(c).map(s=>safe(s).replaceAll("/","/\\allowbreak{}")).join(", ")+".");
    if(keys.length)text.push("Sources for the experiment and evaluation methods: \\cite{"+keys.join(",")+"}.");
    if(c.analysis&&valid.length){
      const a=workspace.settings(c),m=chance.sample(rows,a.threshold,a.classMod,a.residue,manifest,c).model;
      text.push("\\subsection*{Extra-digit analysis}",
        "Threshold $t="+a.threshold+"$. Selected class: "+(a.residue==="all"?"all tested classes.":"$p\\equiv "+a.residue+"\\pmod{"+a.classMod+"}$."));
      if(m.reason)text.push(safe(m.reason));
      else{
        const prob=m.tail.upperPower10===undefined?String(Number(m.tail.value.toPrecision(10))):"below 10 to the power -"+m.tail.upperPower10;
        text.push("The cohort comprises "+m.count+" distinct primes with common exponent at least $t$ and discrepancy divisible by $p^{t-1}$. Observed hits: "+m.hits.length+
          ". Under the independent uniform next-digit model, the expected count is "+m.mean.toPrecision(7)+" and the Poisson--binomial upper-tail probability is "+prob+".");
      }
    }
    if(fit){
      text.push("\\subsection*{Fitted discrepancy digit}","Target: $(L-U)/p^{"+fit.settings.power+"}\\bmod p$. Height bound: "+fit.settings.height+
        ". The search "+(fit.complete?"completed within the specified box.":"reached its enumeration limit.")+
        " It found "+safe(fit.allMatches)+" candidates verified on both samples"+(fit.complete?".":" before stopping.")+
        " Listed candidates are empirical relations.");
      const show=xs=>xs.map(exact).join(",\\allowbreak{} ");
      text.push("Training primes: "+show(fit.training)+". Holdout primes: "+show(fit.holdout)+".");
      text.push("Ordered basis: "+fit.settings.basis.map(s=>"$"+parse(s)+"$").join(", ")+".");
      for(const [a,b] of fit.collisions??[])text.push("Coincident on every training prime: $"+parse(a)+"$ and $"+parse(b)+"$.");
      for(const v of fit.candidates)text.push("Coefficient numerators $("+v.numerators.map(exact).join(",")+")$ with common denominator $"+exact(v.denominator)+"$.");
    }
    text.push("\\subsection*{Per-prime evidence}","Entries use unsigned canonical residues. A displayed $\\ge$ records a lower bound.");
    for(const r of rows){
      const comp=discovery.rowComparison(r);
      text.push("\\par\\noindent\\textbf{$p="+exact(r.p)+"$}. "+safe(r.status)+".");
      for(const [id,x] of [["A",r.a],["B",r.b]])if(x)text.push("$m_"+id+"="+exact(x.m)+"$, $S_"+id+"="+exact(x.sum)+"\\pmod{p^{"+x.sumExponent+"}}$"+
        (x.last==null?".":", $T_"+id+"="+exact(x.last)+"\\pmod{p^{"+x.lastExponent+"}}$."));
      if(r.research)for(const [k,v] of Object.entries(r.research))if(typeof v==="bigint"||k==="reference")text.push(safe(k)+" = "+exact(v)+".");
      if(comp){text.push("$e="+comp.precision+"$, $L="+exact(comp.left)+"$, $U="+exact(comp.right)+"$, $v_p(L-U)"+(comp.valuationExact?"=":"\\ge ")+comp.valuation+"$.");
        if(comp.liftWarning)text.push(safe(comp.liftWarning));}
      for(const k of c.analysis?.columns??[])text.push(safe(workspace.label(k,c))+" = "+exact(workspace.value(k,r))+".");
      const rowMethods=[r.a?.method,r.b?.method,r.research?.method].filter(Boolean);
      if(rowMethods.length)text.push("Method: "+[...new Set(rowMethods)].map(safe).join(", ")+".");
      if(r.primality)text.push("Primality: "+safe(r.primality)+".");
      if(r.spotCheck)text.push("Direct check: "+(r.spotCheck.passed?"passed":"failed")+".");
      if(r.error)text.push(safe(r.error)+".");
    }
    if(bibs.length)text.push("\\bibliographystyle{plain}","\\bibliography{\\jobname-sources}");
    return text.concat("\\end{document}","").join("\n");
  }
  return {document,sourceKeys};
})();
