const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const root = path.resolve(__dirname, "../..");
const app = fs.readFileSync(path.join(root,"Central-Binomial-Endpoint-Workbench-Extended.html"),"utf8");
const {modularForms:mf,engine,experiments,lab} = new Function(app.split("<script>")[1].split("(function attachUI")[0]+"\nreturn {modularForms,engine,experiments,lab};")();
function expand(rows,B){
  const iter=mf.expansion(rows,B);
  for(;;){const s=iter.next();if(s.done)return s.value;}
}
// Reference multiplies the defining finite factors (1-q^dn), one factor at a time.
function direct(rows,B){
  const h=rows.reduce((s,[d,r])=>s+d*r,0);
  const a=Array(Math.max(0,B-Math.ceil(h/24)+1)).fill(0n);
  if(a.length)a[0]=1n;
  for(const [d,r] of rows)for(let j=d;j<a.length;j+=d)
    for(let k=0;k<r;k++)for(let n=a.length-1;n>=j;n--)a[n]-=a[n-j];
  return {offset24:h,coefficients:a};
}
for(const rows of [[],[[1,24]],[[2,4],[4,4]],[[1,1]],[[2,1],[2,2],[5,0]],[[1,48]],[[999999,1]]])
  for(const bound of [1,2,23,199,500])assert.deepEqual(expand(rows,bound),direct(rows,bound));
const eta=mf.presets.kilbourn.factors,table=mf.primeTable(expand(eta,500),500),spec=mf.initial();
assert.equal(Object.keys(table).length,95);
assert.equal(table[2],"0");assert.equal(table[3],"-4");assert.equal(table[5],"-2");
assert.equal(table[7],"24");assert.equal(table[11],"-44");assert.equal(table[13],"22");
const delta=mf.primeTable(expand([[1,24]],500),500);
for(const [p,a] of [[2,-24],[3,252],[5,4830],[7,-16744],[11,534612]])assert.equal(delta[p],String(a));
// Independent Hensel reference determines each digit with a linear equation modulo p.
function digitLift(p,a,k,eps,e){
  const mod=x=>(x%p+p)%p;
  const det=BigInt(eps)*p**BigInt(k-1);
  let x=mod(a),m=p,inv=0n;
  for(let u=1n;u<p;u++)if(mod(u*(2n*x-a))===1n){inv=u;break;}
  assert.notEqual(inv,0n);
  for(let j=1;j<e;j++){
    const f=x*(x-a)+det;assert.equal(f%m,0n);x+=m*mod(-(f/m)*inv);m*=p;
  }
  return x;
}
let ordinary=0,comparisons=0;
for(const [n,a] of Object.entries(table)){
  const p=BigInt(n),ap=BigInt(a);
  if(p===2n||ap%p===0n)continue;
  ordinary++;
  for(let e=1;e<=8;e++){
    const {root}=mf.inspect(p,spec,table,e);assert.equal(root,digitLift(p,ap,4,1,e));comparisons++;
    if(e===4)assert.equal(root,engine.mod(ap-p**3n*engine.inv(ap,p**4n),p**4n));
  }
}
assert.equal(ordinary,93);
assert.deepEqual(lab.digits(mf.inspect(5n,spec,table,4).root,5n,4,false),[3n,4n,4n,2n]);
assert.throws(()=>mf.inspect(2n,spec,table,4),/level prime/);
assert.throws(()=>mf.inspect(11n,spec,table,4),/nonordinary/);
assert.throws(()=>mf.inspect(503n,spec,table,4),/generated bound/);
assert.throws(()=>mf.primeTable(expand([[1,1]],7),7),/integral/);
assert.throws(()=>mf.factors([[1,-1]]));assert.throws(()=>expand([[1,24]],10001));assert.throws(()=>mf.validateTable({9:"10"}));
assert.throws(()=>mf.inspect(5n,{...spec,kind:"custom",factors:[[1,24]]},delta,2),/documented/);
const supplied={...mf.initial("imported"),eigenform:{name:"Quadratic test fixture",level:"5",weight:2,discriminant:5,source:"Synthetic arithmetic test"}};
for(const n of [2,3,7,11,13,17,19]){
  const p=BigInt(n),ap=1n,eps=[1,4].includes(n%5)?1:-1;
  for(let e=1;e<=8;e++)assert.equal(mf.inspect(p,supplied,{[p]:String(ap)},e).root,digitLift(p,ap,2,eps,e));
}
const large=(1n<<256n)-(1n<<32n)-977n,e=8,M=large**8n;
const {root:x,eps}=mf.inspect(large,supplied,{[large]:"17"},e);
assert.equal((x*(x-17n)+BigInt(eps)*large)%M,0n);assert.equal(x%large,17n);
assert.throws(()=>mf.definition({...supplied,eigenform:{...supplied.eigenform,discriminant:-4}}));
assert.throws(()=>mf.coefficient(7n,supplied,{5:"0"}),/supplied/);
for(const name of ["04","11","12"]){
  const file=fs.readdirSync(path.join(root,"experiments")).find(n=>n.startsWith(name+"-"));
  const c=JSON.parse(fs.readFileSync(path.join(root,"experiments",file))).setup;
  c.traces=table;experiments.validateQuerySetup(c);
  const parsed=[experiments.parseExpr(c.left),experiments.parseExpr(c.right)];
  let count=0,agreements=0;
  for(const n of c.primes.split(",").map(x=>BigInt(x.trim()))){
    const row=experiments.runPrime(n,c,parsed,{});assert.ok(["Agrees","Differs"].includes(row.status));
    assert.equal(BigInt(row.compare.invariants.ap.value),BigInt(table[n]));
    if(name==="12")assert.equal(row.compare.right,mf.inspect(n,spec,table,4).root);
    count++;if(row.status==="Agrees")agreements++;
  }
  assert.equal(count,name==="04"?94:93);assert.equal(agreements,name==="04"?94:1);
}
console.log("Direct eta products through 500, published coefficients, "+comparisons+" ordinary level-8 prime/precision cases, quadratic characters, a 256-bit supplied-prime fixture and all three Kilbourn experiments passed.");
