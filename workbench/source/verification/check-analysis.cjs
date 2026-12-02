const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const crypto = require("node:crypto").webcrypto;
const root = path.resolve(__dirname, "../..");
const html = fs.readFileSync(path.join(root, "Central-Binomial-Endpoint-Workbench-Extended.html"), "utf8");
const mod = html.split("<script>")[1].split("(function attachUI")[0];
const {engine, liftedInvariants, lab, experiments, chance, workspace, report, resultFiles} = new Function(
  "crypto", mod+"\nreturn {engine,liftedInvariants,lab,experiments,chance,workspace,report,resultFiles};")(crypto);
const cases = name => JSON.parse(fs.readFileSync(path.join(root,"experiments",name+".json"),"utf8"));
function choose(n,k){
  let x=1n;
  for(let i=1n;i<=k;i++)x=x*(n-i+1n)/i;
  return x;
}
// Exact Euler integers and rational Bernoulli numbers from their defining recurrences.
const euler=[1n], bernoulli=[[1n,1n]];
for(let n=1;n<=102;n++){
  let e=0n,b=0n,d=1n;
  for(let j=0;j<n;j++){
    if(!(n%2))e+=choose(BigInt(n),BigInt(j))*euler[j];
    if(n<=50){
      const [x,y]=bernoulli[j];
      b=b*y+choose(BigInt(n+1),BigInt(j))*x*d;d*=y;
      const g=lab.gcd(b<0n?-b:b,d);b/=g;d/=g;
    }
  }
  euler.push(-e);
  if(n<=50)bernoulli.push([-b,BigInt(n+1)*d]);
}
for(let p=5n;p<=53n;p+=2n){
  if(!engine.prime(p))continue;
  const n=Number(p-3n),m=p*p;
  assert.deepEqual(liftedInvariants.eulerPair(p),[euler[n],euler[Number(2n*p-4n)]].map(x=>engine.mod(x,m)));
  const [a,b]=bernoulli[n];assert.equal(liftedInvariants.bernoulli(p),engine.mod(a*engine.inv(b,m),m));
}
const make=(p,valuation,precision=5)=>({p:BigInt(p),status:"Observed",compare:lab.discrepancy(BigInt(p)**BigInt(valuation),0n,BigInt(p),precision)});
const complete={state:"completed"};
const tiny=[make(5,5),make(7,4),make(11,5),make(13,2),make(17,4,4),make(5,5)];
const conditional=chance.sample(tiny,5,4,"all",complete);
assert.equal(conditional.model.count,3);assert.equal(conditional.model.below,1);assert.equal(conditional.model.tooShort,1);
assert.deepEqual(conditional.model.hits,[5n,11n]);
let exactTail=0;
for(let mask=0;mask<8;mask++){
  let mass=1,k=0;[5,7,11].forEach((p,j)=>{if(mask>>j&1){mass/=p;k++;}else mass*=1-1/p;});
  if(k>=2)exactTail+=mass;
}
assert.ok(Math.abs(conditional.model.tail.value-exactTail)<1e-14);
assert.equal(chance.sample(tiny,5,4,1,complete).model.count,1);
assert.equal(chance.sample(tiny,5,4,"all",{...complete,hitsOnly:true}).model.tail,undefined);
assert.equal(chance.sample(tiny,5,4,"all",{state:"stopped"}).model.tail,undefined);
assert.equal(chance.tail([.2,.3],0,.5).value,1);
assert.ok(chance.tail(Array(500).fill(.001),500,.5).upperPower10>300);
assert.ok(chance.probability((1n<<1024n)+643n)>0);
const series=cases("vandiver-quarter-theorem-3-2").setup;
const small=experiments.runPrime(149n,series,[series.left,series.right].map(experiments.parseExpr));
assert.equal(workspace.value("left:3",small),67n);assert.equal(workspace.value("difference:3",small),0n);
assert.equal(workspace.value("left:4",small),"Insufficient precision");assert.equal(workspace.value("mA",small),37n);
const builder={atoms:["q(2)","E"],weight:2,signs:["leg(-2,p)"],constant:true,custom:"2: q(2)+q(3)"};
const products=workspace.products(builder);
assert.ok(products.includes("leg(-2,p)*E")&&products.includes("q(2)*q(2)")&&products.includes("leg(-2,p)*(q(2)+q(3))"));
assert.ok(!products.includes("q(2)*E"));assert.equal(products.length,new Set(products).size);
assert.throws(()=>workspace.products({...builder,custom:"0: x"}));
assert.deepEqual(workspace.settings({...series,analysis:undefined}).columns,["mA","left:3","agreement"]);
assert.deepEqual(workspace.settings({...series,left:"S",analysis:undefined}).basis,["1"]);
for(const f of fs.readdirSync(path.join(root,"experiments")).filter(x=>x.endsWith(".json"))){
  const example=cases(f.slice(0,-5));workspace.settings(example.setup);
  const c={...example.setup,provenance:example.experiment};
  assert.ok(report.sourceKeys(c,[]).length);
}
const tex=report.document({...series,title:"A_%{x} \\input{untrusted}",provenance:cases("vandiver-quarter-theorem-3-2").experiment},[small],complete);
assert.ok(tex.includes("\\begin{filecontents*}")&&tex.includes("EndpointR3")&&tex.includes("\\textbackslash{}input\\{untrusted\\}"));
const all={version:1,setup:series,manifest:complete,results:[small]};
const restore=resultFiles.decode(JSON.stringify(all,(_,v)=>typeof v==="bigint"?String(v):v));
assert.equal(workspace.value("left:3",restore.rows[0]),67n);
console.log("Direct two-digit invariants, conditional chance tails, class selection, saved settings, basis products, Vandiver columns and LaTeX provenance passed.");
