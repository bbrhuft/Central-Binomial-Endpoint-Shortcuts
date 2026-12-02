const assert = require("node:assert/strict");
const { readFileSync } = require("node:fs");
const { resolve } = require("node:path");
const crypto = require("node:crypto").webcrypto;

const html = readFileSync(resolve(__dirname, "../../Central-Binomial-Endpoint-Workbench-Extended.html"), "utf8");
const modules = html.split("<script>")[1].split("(function attachUI")[0];
const { engine, lab, discovery, modularRelations } = new Function(
  "crypto", modules + "\nreturn {engine,lab,discovery,modularRelations};"
)(crypto);

async function checkEightTerms() {
  const bases = [2n, 3n, 5n, 7n, 11n, 13n, 17n, 19n];
  const numerator = [13n, -11n, 0n, 8n, -17n, 23n, 5n, -2n];
  const primes = [];
  for (let p = 101n; primes.length < 70; p += 2n)
    if (engine.prime(p)) primes.push(p);
  const settings = { basis: bases.map(a => "q(" + a + ")"), height: 512, power: 2 };
  const rows = primes.map(p => {
    const features = bases.map(a => (engine.pow(a, p-1n, p*p)-1n)/p);
    const value = engine.mod(features.reduce((sum, x, i) => sum + x*numerator[i], 0n)*engine.inv(144n, p), p);
    return { p, compare: lab.discrepancy(p*p*value, 0n, p, 3) };
  });
  const result = await discovery.fit(rows, {}, settings, { cancelled: false });
  assert(result.complete);
  assert.equal(result.allMatches, 1);
  assert.deepEqual(result.candidates[0].numerators, numerator);
  assert.equal(result.candidates[0].denominator, 144n);
  assert.equal(result.holdout.length, 21);

  const last = rows.at(-1), p = last.p;
  const corrupted = [...rows.slice(0,-1), { p, compare: lab.discrepancy(last.compare.left+p*p, 0n, p, 3) }];
  const failed = await discovery.fit(corrupted, {}, settings, { cancelled: false });
  assert(failed.complete);
  assert.equal(failed.trainMatches, 1);
  assert.equal(failed.allMatches, 0);
  assert.equal(failed.trainingOnly[0].verified, result.holdout.length-1);

  const tooSmall = await discovery.fit(rows, {}, { ...settings, height: 100 }, { cancelled: false });
  assert(tooSmall.complete);
  assert.equal(tooSmall.allMatches, 0);
}

async function checkChangingPivot() {
  const train = [
    { p: 5n, x: [1n,0n], d: 2n },
    { p: 7n, x: [0n,1n], d: 0n },
    { p: 11n, x: [3n,5n], d: 6n },
    { p: 13n, x: [4n,1n], d: 8n },
  ];
  const holdout = [{ p: 17n, x: [2n,3n], d: 4n }];
  const result = await modularRelations.find(train, holdout, 2, 4, () => undefined);
  const brute = [];
  for (let d=1n; d<=4n; d++)
    for (let x=-4n; x<=4n; x++)
      for (let y=-4n; y<=4n; y++)
        if (lab.gcd(lab.gcd(d,x),y)===1n &&
            [...train,...holdout].every(row => d%row.p && (x*row.x[0]+y*row.x[1]-d*row.d)%row.p===0n))
          brute.push([x,y,d].join(","));
  assert(result.complete);
  assert.deepEqual(result.candidates.map(c => [...c.numerators,c.denominator].join(",")).sort(), brute.sort());
}

(async () => {
  await checkEightTerms();
  await checkChangingPivot();
  console.log("Exact eight-term recovery, height cutoff, holdout rejection, and changing-pivot constraints passed.");
})().catch(err => { console.error(err); process.exitCode = 1; });
