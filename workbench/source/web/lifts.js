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
