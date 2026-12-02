const workspace = (() => {
  const clean=s=>String(s??"").replace(/\s/g,"");
  const atoms=[
    ["q(2)",1],["q(3)",1],["H((p-1)/2,1)",1],["E",2],["B(p-3)",3],["a",1],["ap",1],["mfroot",1]
  ];
  const signs=["chi","leg(-1,p)","leg(-2,p)","leg(3,p)","leg(-3,p)"];
  const basic=["mA","mB","agreement","precision","valuation"];
  const columnOK=k=>basic.includes(k)||/^(left|right|difference):[0-7]$/.test(k);
  const integer=(n,lo,hi)=>Number.isInteger(n)&&n>=lo&&n<=hi;
  function series(route,alpha,beta,z,weight,cut){
    const s=route?.series;
    return route?.family==="hyper"&&s&&[s.alpha,s.beta,s.z,s.weight,s.cutoff].map(clean).join("|")===[alpha,beta,z,weight,cut].join("|");
  }
  function normalizedQuarter(c){
    return c.research==="quarter-fourth"||(!c.research&&["expr","query",undefined].includes(c.type)&&
      !Number(c.shiftA)&&series(c.a,"1/2","","1","1","1/4")&&clean(c.left)==="T/(chi*R)");
  }
  function quarterTheorem(c){
    return normalizedQuarter(c)&&!c.research&&!Number(c.shiftB)&&
      clean(c.right)==="1+p^2*(2*Euler2(p-3)-Euler2(2*p-4))/4";
  }
  function bauerTail(c){
    return !c.research&&c.type==="query"&&!Number(c.shiftA)&&!Number(c.shiftB)&&clean(c.left)==="S"&&clean(c.right)==="S2"&&
      series(c.a,"1/2,1/2,1/2","1,1","-1","1,4","1/1")&&series(c.b,"1/2,1/2,1/2","1,1","-1","1,4","1/2");
  }
  function sunHalf(c){
    return c.research==="sun-fourth"||(!c.research&&clean(c.left)==="S"&&clean(c.right)==="chi"&&
      (series(c.a,"1/2","","1/2","1","1/2")||c.a?.family==="eighth"&&c.a.cut==="half"));
  }
  function defaults(c){
    const quarter=normalizedQuarter(c),bauer=bauerTail(c),sun=sunHalf(c);
    return {basis:sun?["leg(-2,p)*E","chi*E"]:["1"],height:4,power:sun?2:bauer?4:quarter?3:0,
      columns:quarter?["mA","left:3","agreement"]:bauer?["mA","mB","valuation"]:[],
      classMod:8,threshold:bauer?5:quarter?4:3,residue:"all",digits:"padic",hideSkipped:true,
      builder:sun?{atoms:["E"],signs:["chi","leg(-2,p)"],weight:2,constant:true,custom:""}:{atoms:[],signs:[],weight:2,constant:true,custom:""}};
  }
  function settings(c){
    const d=defaults(c),v=c.analysis;
    if(v===undefined)return d;
    if(!v||typeof v!=="object"||Array.isArray(v))throw Error("Invalid saved Analysis settings");
    const a={...d,...v,builder:{...d.builder,...v.builder}};
    const unique=(list,n,test)=>Array.isArray(list)&&list.length<=n&&list.every(test)&&new Set(list).size===list.length;
    if(!Array.isArray(a.basis)||!a.basis.length||a.basis.length>8||!a.basis.every(s=>typeof s==="string"&&s.trim().length&&s.length<=400))throw Error("Save one to eight nonempty basis expressions");

    if(!integer(a.height,1,1000000)||!integer(a.power,0,7)||!integer(a.threshold,1,8)||![4,8,12,24].includes(a.classMod)||
       !(a.residue==="all"||integer(a.residue,0,a.classMod-1)))throw Error("Invalid analysis power, height, threshold or residue class");
    if(!unique(a.columns,29,k=>typeof k==="string"&&columnOK(k)))throw Error("Invalid result column selection");
    if(!unique(a.builder.atoms,atoms.length,s=>atoms.some(([v])=>v===s))||!unique(a.builder.signs,signs.length,s=>signs.includes(s))||
       !integer(a.builder.weight,1,4)||typeof a.builder.constant!=="boolean")throw Error("Invalid basis builder choices");
    if(!["padic","balanced","decimal"].includes(a.digits)||typeof a.hideSkipped!=="boolean")throw Error("Invalid result display settings");
    customAtoms(a.builder.custom);return a;
  }
  function customAtoms(text){
    if(typeof text!=="string"||text.length>1700)throw Error("Invalid custom invariant list");
    const lines=text.split(/\r?\n/).map(x=>x.trim()).filter(Boolean);
    if(lines.length>4)throw Error("Add at most four custom invariants");
    return lines.map(line=>{
      const match=/^([1-4])\s*:\s*(.+)$/.exec(line);
      if(!match)throw Error("Enter each custom invariant as weight: expression (weight 1 to 4)");
      const name=match[2].trim();experiments.parseExpr(name);
      return ["("+name+")",Number(match[1])];
    });
  }
  function products(opts){
    const selected=atoms.filter(([s])=>opts.atoms.includes(s)).concat(customAtoms(opts.custom??""));
    const base=opts.constant?["1"]:[];
    function visit(start,left,terms){
      for(let i=start;i<selected.length;i++){
        const [name,w]=selected[i];if(w>left)continue;
        const next=[...terms,name];
        base.push(next.join("*"));
        visit(i,left-w,next);
      }
    }
    visit(0,opts.weight,[]);
    const twisted=opts.signs.flatMap(sign=>base.map(s=>s==="1"?sign:sign+"*"+s));
    return [...new Set([...base,...twisted])];
  }
  function label(key,setup){
    const labels={mA:"Inclusive m (A)",mB:"Inclusive m (B)",agreement:"Agreement through",precision:"Common precision",valuation:"vₚ(Left − Right)"};
    if(labels[key])return labels[key];
    const [side,j]=key.split(":");
    const name=side==="difference"?"Left − Right":side==="right"?"Right":normalizedQuarter(setup)?"Nₚ":"Left";
    return "Coefficient of p^"+j+" in "+name;
  }
  function value(key,row){
    if(key==="mA")return row.a?.m??row.research?.cutoff??"—";
    if(key==="mB")return row.b?.m??"—";
    const c=discovery.rowComparison(row);if(!c)return /^No common digits after normalization/.test(row.error??"")?"Insufficient precision":"—";
    if(key==="valuation")return (c.valuationExact?"":"≥")+c.valuation;
    if(key==="agreement")return c.valuation===0?"Units differ":"p^"+c.valuation;
    if(key==="precision")return "p^"+c.precision;
    const [side,j]=key.split(":");
    if(c.precision<=Number(j))return "Insufficient precision";
    return c[side]/(row.p**BigInt(j))%row.p;
  }
  return {atoms,signs,basic,normalizedQuarter,quarterTheorem,bauerTail,sunHalf,settings,defaults,products,label,value};
})();
