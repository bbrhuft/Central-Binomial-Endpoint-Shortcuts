package main

import (
	"context"
	"fmt"
	"math/big"
	"regexp"
	"strings"
	"time"
)

const (
	nativePrimeLimit    = 1_000_000_000_000
	seriesCutoffLimit   = 250_000_000
	singularCutoffLimit = 100_000
)

type seriesSpec struct {
	Alpha  string `json:"alpha"`
	Beta   string `json:"beta"`
	Z      string `json:"z"`
	Weight string `json:"weight"`
	Cutoff string `json:"cutoff"`
	Digits int    `json:"digits"`
}

type seriesQuery struct {
	alpha, beta, weight []*big.Rat
	z, cutoff           *big.Rat
	fraction            bool
	digits              int
}

var rationalPattern = regexp.MustCompile(`^[+-]?[0-9]{1,60}(/[0-9]{1,60})?$`)

func parseRational(raw string) (*big.Rat, error) {
	s := strings.TrimSpace(raw)
	if !rationalPattern.MatchString(s) {
		return nil, fmt.Errorf("invalid rational %q", s)
	}
	n, d, fractional := strings.Cut(s, "/")
	numerator, _ := new(big.Int).SetString(n, 10)
	denominator := big.NewInt(1)
	if fractional {
		denominator.SetString(d, 10)
	}
	if denominator.Sign() == 0 {
		return nil, fmt.Errorf("invalid rational %q", s)
	}
	return new(big.Rat).SetFrac(numerator, denominator), nil
}

func parseRationalList(raw string, emptyAllowed bool) ([]*big.Rat, error) {
	if emptyAllowed && strings.TrimSpace(raw) == "" {
		return nil, nil
	}
	items := strings.Split(raw, ",")
	if len(items) > 8 {
		return nil, fmt.Errorf("use up to eight parameters or coefficients in each list")
	}
	result := make([]*big.Rat, len(items))
	for i, item := range items {
		v, err := parseRational(item)
		if err != nil {
			return nil, err
		}
		result[i] = v
	}
	return result, nil
}

func parseSeries(spec seriesSpec) (*seriesQuery, error) {
	out := &seriesQuery{digits: spec.Digits}
	if spec.Digits < 1 || spec.Digits > 8 {
		return nil, fmt.Errorf("use 1 through 8 precision digits")
	}
	var err error
	if out.alpha, err = parseRationalList(spec.Alpha, true); err != nil {
		return nil, err
	}
	if out.beta, err = parseRationalList(spec.Beta, true); err != nil {
		return nil, err
	}
	if out.weight, err = parseRationalList(spec.Weight, false); err != nil {
		return nil, err
	}
	if out.z, err = parseRational(spec.Z); err != nil {
		return nil, err
	}
	out.fraction = strings.Contains(spec.Cutoff, "/")
	out.cutoff, err = parseRational(spec.Cutoff)
	if err != nil || out.cutoff.Sign() < 0 ||
		(out.fraction && out.cutoff.Cmp(big.NewRat(1, 1)) > 0) {
		return nil, fmt.Errorf("cutoff must be an integer m or a fraction of p−1 between 0 and 1")
	}
	return out, nil
}

func (q *seriesQuery) endpoint(p uint64) (uint64, error) {
	m := new(big.Int).Set(q.cutoff.Num())
	if q.fraction {
		m.Mul(m, new(big.Int).SetUint64(p-1)).Quo(m, q.cutoff.Denom())
	}
	if !m.IsUint64() || m.Uint64() > seriesCutoffLimit {
		return 0, fmt.Errorf("Requires a native cutoff m ≤ %d", seriesCutoffLimit)
	}
	return m.Uint64(), nil
}

type seriesResult struct {
	Prime  uint64  `json:"p,string"`
	Cutoff uint64  `json:"m,string"`
	Sum    string  `json:"sum,omitempty"`
	Last   string  `json:"last,omitempty"`
	Method string  `json:"method,omitempty"`
	Error  string  `json:"error,omitempty"`
	Millis float64 `json:"milliseconds"`
}

func ratioConstants(q *seriesQuery) (*big.Int, *big.Int) {
	n, d := new(big.Int).Set(q.z.Num()), new(big.Int).Set(q.z.Denom())
	for _, a := range q.alpha {
		d.Mul(d, a.Denom())
	}
	for _, b := range q.beta {
		n.Mul(n, b.Denom())
	}
	return n, d
}

func ratioFactors(buf *big.Int, k *big.Int, params []*big.Rat, modulus *big.Int) {
	var factor big.Int
	for _, r := range params {
		factor.Mul(k, r.Denom()).Add(&factor, r.Num())
		buf.Mul(buf, &factor)
		if modulus != nil {
			buf.Mod(buf, modulus)
		}
	}
}

func weightAt(buf *big.Int, k *big.Int, weight []big.Int, modulus *big.Int) {
	buf.SetInt64(0)
	for i := len(weight) - 1; i >= 0; i-- {
		buf.Mul(buf, k).Add(buf, &weight[i]).Mod(buf, modulus)
	}
}

func evaluateSeries(ctx context.Context, q *seriesQuery, p uint64) (result seriesResult) {
	result.Prime = p
	start := time.Now()
	defer func() { result.Millis = float64(time.Since(start)) / float64(time.Millisecond) }()
	m, err := q.endpoint(p)
	result.Cutoff = m
	if err != nil {
		result.Error = err.Error()
		return
	}
	prime := new(big.Int).SetUint64(p)
	modulus := new(big.Int).Exp(prime, big.NewInt(int64(q.digits)), nil)
	var remainder big.Int
	for _, list := range [][]*big.Rat{q.alpha, q.beta, q.weight, {q.z}} {
		for _, x := range list {
			if remainder.Mod(x.Denom(), prime).Sign() == 0 {
				result.Error = "parameter or weight denominator is divisible by p"
				return
			}
		}
	}
	for _, b := range q.beta {
		if b.IsInt() && b.Sign() <= 0 && b.Num().Cmp(new(big.Int).Neg(new(big.Int).SetUint64(m))) > 0 {
			result.Error = "lower parameter gives a zero denominator within the truncation"
			return
		}
	}
	weights := make([]big.Int, len(q.weight))
	for i, w := range q.weight {
		weights[i].ModInverse(w.Denom(), modulus)
		weights[i].Mul(&weights[i], w.Num()).Mod(&weights[i], modulus)
	}
	recurrence := newSeriesRecurrence(q, p, modulus, weights)
	effective := seriesLength(q, m)
	sum, last, method, err := recurrence.evaluate(ctx, effective)
	result.Method = method
	if err == nil && effective < m {
		last.SetInt64(0)
	}
	if err != nil {
		result.Error = err.Error()
		return
	}
	result.Sum, result.Last = sum.String(), last.String()
	return
}
