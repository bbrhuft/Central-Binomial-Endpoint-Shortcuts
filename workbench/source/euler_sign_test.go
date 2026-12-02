package main

import (
	"context"
	"math/big"
	"strconv"
	"testing"
)

func TestEulerWindowsAndSunControlBothClasses(t *testing.T) {
	// Generate the ordinary Euler numbers from sech(t), independently of
	// the quarter harmonic congruence used in the production evaluator.
	var numbers [110]big.Int
	numbers[0].SetInt64(1)
	for n := 2; n < len(numbers); n += 2 {
		var term big.Int
		for k := 0; k < n; k += 2 {
			term.Binomial(int64(n), int64(k)).Mul(&term, &numbers[k])
			numbers[n].Sub(&numbers[n], &term)
		}
	}
	ctx := context.Background()
	for p := uint64(5); p <= 109; p += 2 {
		if !verifiedPrime(p) {
			continue
		}
		prime := new(big.Int).SetUint64(p)
		want := new(big.Int).Mod(&numbers[p-3], prime).Uint64()
		if !researcherEligible(p, "euler-windows") || !researcherEligible(p, "sun-fourth") {
			t.Fatalf("p=%d should be allowed in both presets", p)
		}
		if researcherEligible(p, "quarter-fourth") != (p%4 == 1) {
			t.Fatalf("p=%d has the wrong quarter-lift eligibility", p)
		}
		got, _, err := fastEulerResidue(ctx, p)
		if err != nil || got != want {
			t.Fatalf("p=%d: E=%d, want %d (%v)", p, got, want, err)
		}
		r := runNativeRow(ctx, p, batchJob{Mode: "sun-fourth"}, sunSeries)
		row := completeHeadless(r, "sun-fourth", 0, 4)
		if row["error"] != nil {
			t.Fatalf("p=%d: %v", p, row)
		}
		sign := big.Jacobi(big.NewInt(-2), prime)
		digit := want * powerMod(4, p-2, p) % p
		if sign < 0 && digit != 0 {
			digit = p - digit
		}
		if row["thirdDigit"] != strconv.FormatUint(digit, 10) {
			t.Fatalf("p=%d: wrong Sun digit: %v", p, row)
		}
	}
}

func TestBGSEulerWithNegativeLegendreSign(t *testing.T) {
	const p = uint64(100000007)
	ctx := context.Background()
	got, method, err := fastEulerResidue(ctx, p)
	want, linearErr := eulerResidue(ctx, p)
	if !verifiedPrime(p) || p%4 != 3 || got == 0 || got != want || method != "BGS Euler product" || err != nil || linearErr != nil {
		t.Fatalf("p=%d: got %d from %s (%v); want a nonzero residue %d (%v)", p, got, method, err, want, linearErr)
	}
}
