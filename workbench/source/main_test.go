package main

import (
	"context"
	"math/big"
	"testing"
)

func TestQuarterKernels(t *testing.T) {
	ctx := context.Background()
	for p := uint64(5); p < 1200; p += 4 {
		if !verifiedPrime(p) {
			continue
		}
		q := (p - 1) / 4
		var harmonic uint64
		for k := uint64(1); k <= q; k++ {
			inv := powerMod(k, p-2, p)
			harmonic = (harmonic + inv*inv) % p
		}
		wantEuler := harmonic * powerMod(4, p-2, p) % p
		gotEuler, err := eulerResidue(ctx, p)
		if err != nil || gotEuler != wantEuler {
			t.Fatalf("p=%d: Euler residue got %d (%v), want %d", p, gotEuler, err, wantEuler)
		}
		wantBinomial := new(big.Int).Binomial(int64(2*q), int64(q))
		modulus := new(big.Int).Exp(big.NewInt(int64(p)), big.NewInt(4), nil)
		wantBinomial.Mod(wantBinomial, modulus)
		gotBinomial, err := quarterBinomial(ctx, p)
		if err != nil || gotBinomial != wantBinomial.String() {
			t.Fatalf("p=%d: binomial got %s (%v), want %s", p, gotBinomial, err, wantBinomial)
		}
	}
}

func TestArchivedQuarterResidues(t *testing.T) {
	const p = 2946901
	results := evaluateBatch(context.Background(), batchJob{Mode: "quarter-fourth", Primes: []uint64{13, 149, 241, p}}, nil, 3)
	for i, want := range []struct {
		euler    uint64
		binomial string
	}{
		{10, ""},
		{0, "219161702"},
		{0, "1899372303"},
		{0, "11873678293748115991464247"},
	} {
		got := results[i]
		if got.Euler == nil || *got.Euler != want.euler || got.Binomial != want.binomial {
			t.Fatalf("p=%d: got E=%d and C=%q, want E=%d and C=%q", got.Prime, *got.Euler, got.Binomial, want.euler, want.binomial)
		}
	}
}
