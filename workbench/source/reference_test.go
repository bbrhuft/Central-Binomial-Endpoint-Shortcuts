package main

import (
	"context"
	"math/big"
	"testing"
)

func TestBlockProducts(t *testing.T) {
	ctx := context.Background()
	for _, p := range []uint64{101, 1009, 65537, 1000033} {
		m := (p - 1) / 4
		for _, exponent := range []int{1, 4, 8} {
			prime := new(big.Int).SetUint64(p)
			modulus := new(big.Int).Exp(prime, big.NewInt(int64(exponent)), nil)
			got, err := fastIntervalProduct(ctx, p+7, p+6+m, p, modulus)
			want, _ := intervalProduct(ctx, p+7, p+6+m, modulus)
			if err != nil || got.Cmp(want) != 0 {
				t.Fatalf("p=%d, exponent=%d: %v != %v (%v)", p, exponent, got, want, err)
			}
		}
	}
}

func TestSeriesExactRationals(t *testing.T) {
	for _, spec := range []seriesSpec{
		{Alpha: "1/2,1/2", Beta: "1", Z: "1", Weight: "1", Cutoff: "499", Digits: 5},
		{Alpha: "1/6,1/2,5/6", Beta: "1,1", Z: "1/4", Weight: "1,2,-1/3", Cutoff: "333", Digits: 4},
		{Alpha: "-3,1/2", Beta: "3/2", Z: "5", Weight: "0,1", Cutoff: "100", Digits: 3},
		{Alpha: "1", Beta: "", Z: "2", Weight: "1", Cutoff: "1151", Digits: 8},
		{Alpha: "1,6", Beta: "6", Z: "1", Weight: "1", Cutoff: "5", Digits: 4},
		{Alpha: "", Beta: "", Z: "2", Weight: "1", Cutoff: "17", Digits: 4},
	} {
		q, err := parseSeries(spec)
		if err != nil {
			t.Fatal(err)
		}
		p := uint64(1009)
		if spec.Cutoff == "5" {
			p = 5
		} // Equal parameters cancel the singular factors.
		m, _ := q.endpoint(p)
		exact, term := new(big.Rat), big.NewRat(1, 1)
		for k := uint64(0); k <= m; k++ {
			tick := big.NewRat(int64(k), 1)
			if k > 0 {
				term.Mul(term, q.z).Quo(term, tick)
				for _, a := range q.alpha {
					term.Mul(term, new(big.Rat).Add(a, big.NewRat(int64(k-1), 1)))
				}
				for _, b := range q.beta {
					term.Quo(term, new(big.Rat).Add(b, big.NewRat(int64(k-1), 1)))
				}
			}
			w := new(big.Rat)
			for i := len(q.weight) - 1; i >= 0; i-- {
				w.Mul(w, tick).Add(w, q.weight[i])
			}
			exact.Add(exact, w.Mul(w, term))
		}
		modulus := new(big.Int).Exp(new(big.Int).SetUint64(p), big.NewInt(int64(spec.Digits)), nil)
		reduce := func(v *big.Rat) string {
			d := new(big.Int).ModInverse(v.Denom(), modulus)
			if d == nil {
				t.Fatalf("test case not integral: %+v", spec)
			}
			return d.Mul(d, v.Num()).Mod(d, modulus).String()
		}
		got := evaluateSeries(context.Background(), q, p)
		if got.Error != "" || got.Sum != reduce(exact) || got.Last != reduce(term) {
			t.Fatalf("bad series at p=%d: %+v %+v", p, spec, got)
		}
	}
}

func TestWolstenholmeControls(t *testing.T) {
	for _, p := range []uint64{5, 17, 1009, 16843, 2124679} {
		got, err := wolstenholmeBinomial(context.Background(), p)
		if err != nil {
			t.Fatal(err)
		}
		prime := new(big.Int).SetUint64(p)
		modulus := new(big.Int).Exp(prime, big.NewInt(4), nil)
		top, _ := intervalProduct(context.Background(), p+1, 2*p-1, modulus)
		bottom, _ := intervalProduct(context.Background(), 1, p-1, modulus)
		top.Mul(top, bottom.ModInverse(bottom, modulus)).Mod(top, modulus)
		if got != top.String() {
			t.Fatalf("p=%d: got %s want %s", p, got, top)
		}
	}
}
