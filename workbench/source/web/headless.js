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
