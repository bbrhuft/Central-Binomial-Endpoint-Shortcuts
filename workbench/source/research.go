package main

import (
	"context"
	"fmt"
	"math/big"
	"time"
)

const (
	quarterNativeLimit      = 1_000_000_000
	eulerDirectLimit        = 100_000_000
	wolstenholmeNativeLimit = 1_100_000_000
)

func researchLimit(mode string) uint64 {
	switch mode {
	case "quarter-fourth", "euler-windows":
		return quarterNativeLimit
	case "wolstenholme-digit":
		return wolstenholmeNativeLimit
	case "sun-fourth":
		return 500_000_000
	default:
		return 0
	}
}

func researcherEligible(p uint64, mode string) bool {
	return p >= 5 && p <= researchLimit(mode) && (mode != "quarter-fourth" || p%4 == 1)
}

func verifiedPrime(p uint64) bool {
	// Go's ProbablyPrime is exact for inputs below 2^64. All request
	// types here have a substantially smaller bound.
	return new(big.Int).SetUint64(p).ProbablyPrime(0)
}

// Lehmer gives H_{floor(p/4)}^(2) = 4*(-1/p)*E_{p-3} (mod p).
func eulerFromQuarterHarmonic(harmonic, p uint64) uint64 {
	e := harmonic * powerMod(4, p-2, p) % p
	if p%4 == 3 && e != 0 {
		return p - e
	}
	return e
}

func fastEulerResidue(ctx context.Context, p uint64) (uint64, string, error) {
	if p <= eulerDirectLimit {
		e, err := eulerResidue(ctx, p)
		return e, "Native Euler recurrence", err
	}
	modulus := new(big.Int).SetUint64(p)
	prod, err := blockProduct(ctx, (p-1)/4, p, 1, taylor, modulus, func(index uint64) block {
		var b block
		b[0].SetUint64(index)
		b[1].SetInt64(1)
		return b
	})
	if err != nil {
		return 0, "", err
	}
	u := powerMod(prod[0].Uint64(), p-2, p)
	h := prod[1].Uint64() * u % p
	value := (h*h%p + p - 2*prod[2].Uint64()*u%p) % p
	return eulerFromQuarterHarmonic(value, p), "BGS Euler product", nil
}

func wolstenholmeBinomial(ctx context.Context, p uint64) (string, error) {
	prime := new(big.Int).SetUint64(p)
	modulus := new(big.Int).Exp(prime, big.NewInt(4), nil)
	num, err := fastIntervalProduct(ctx, p+1, 2*p-1, p, modulus)
	if err != nil {
		return "", err
	}
	den, err := fastIntervalProduct(ctx, 1, p-1, p, modulus)
	if err != nil {
		return "", err
	}
	if den.ModInverse(den, modulus) == nil {
		return "", fmt.Errorf("nonunit Wolstenholme factorial")
	}
	return num.Mul(num, den).Mod(num, modulus).String(), nil
}

type batchJob struct {
	Mode   string      `json:"mode"`
	Primes []uint64    `json:"primes"`
	Full   bool        `json:"full"`
	Series *seriesSpec `json:"series,omitempty"`
}

type nativeRow struct {
	Prime    uint64        `json:"p"`
	Euler    *uint64       `json:"euler,omitempty"`
	Binomial string        `json:"binomial,omitempty"`
	Method   string        `json:"method,omitempty"`
	Series   *seriesResult `json:"series,omitempty"`
	Error    string        `json:"error,omitempty"`
	Millis   float64       `json:"milliseconds"`
}

func runNativeRow(ctx context.Context, p uint64, job batchJob, series *seriesQuery) (row nativeRow) {
	row.Prime = p
	start := time.Now()
	defer func() { row.Millis = float64(time.Since(start)) / float64(time.Millisecond) }()
	if !verifiedPrime(p) {
		row.Error = "Composite or below 2"
		return
	}
	var err error
	switch job.Mode {
	case "series":
		result := evaluateSeries(ctx, series, p)
		row.Series = &result
		row.Method = result.Method
		row.Error = result.Error
	case "wolstenholme-digit":
		row.Binomial, err = wolstenholmeBinomial(ctx, p)
		row.Method = "Native modular factorials"
		if p > 4097 {
			row.Method = "BGS modular factorials"
		}
	default:
		var e uint64
		e, row.Method, err = fastEulerResidue(ctx, p)
		row.Euler = &e
		if err == nil && job.Mode == "sun-fourth" {
			result := evaluateSeries(ctx, series, p)
			row.Series = &result
			row.Method += " + " + result.Method
			row.Error = result.Error
		}
		if err == nil && job.Mode == "quarter-fourth" && (e == 0 || job.Full) {
			row.Binomial, err = quarterBinomial(ctx, p)
			row.Method += " + modular factorials"
			if p > 16389 {
				row.Method += " (BGS)"
			}
		}
	}
	if err != nil {
		row.Error = err.Error()
	}
	return
}

var sunSeries = func() *seriesQuery {
	q, err := parseSeries(seriesSpec{Alpha: "1/2", Z: "1/2", Weight: "1", Cutoff: "1/2", Digits: 4})
	if err != nil {
		panic(err)
	}
	return q
}()
