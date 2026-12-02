package main

import (
	"context"
	"encoding/json"
	"fmt"
	"io"
	"math/big"
	"net/http"
	"regexp"
	"strconv"
)

const maxEtaBound = 40000

type etaRequest struct {
	Factors [][]int `json:"factors"`
	Bound   int     `json:"bound"`
}

type etaResult struct {
	Offset       int      `json:"offset24"`
	Coefficients []string `json:"coefficients"`
}

func etaExpansion(ctx context.Context, req etaRequest) (etaResult, error) {
	if req.Bound < 1 || req.Bound > maxEtaBound || len(req.Factors) > 12 {
		return etaResult{}, fmt.Errorf("native eta generation requires 1 ≤ B ≤ %d and up to twelve factors", maxEtaBound)
	}
	shift, power := 0, 0
	for _, f := range req.Factors {
		if len(f) != 2 || f[0] < 1 || f[0] > 1000000 || f[1] < 0 || f[1] > 48 {
			return etaResult{}, fmt.Errorf("invalid eta multiplier or exponent")
		}
		shift += f[0] * f[1]
		power += f[1]
	}
	if power > 48 {
		return etaResult{}, fmt.Errorf("sum of eta exponents exceeds 48")
	}
	n := max(0, req.Bound-(shift+23)/24+1)
	values := make([]big.Int, n)
	if n > 0 {
		values[0].SetInt64(1)
	}
	var scale, term big.Int
	for _, f := range req.Factors {
		triple := f[1] / 3
		for pass := 0; pass < triple+f[1]%3; pass++ {
			next := make([]big.Int, n)
			for i := range values {
				next[i].Set(&values[i])
			}
			for j := 1; ; j++ {
				first := f[0] * j * (3*j - 1) / 2
				mult := 1
				if pass < triple {
					first = f[0] * j * (j + 1) / 2
					mult = 2*j + 1
				}
				if first >= n {
					break
				}
				if err := ctx.Err(); err != nil {
					return etaResult{}, err
				}
				scale.SetInt64(int64(mult))
				last := first
				if pass >= triple {
					last += f[0] * j
				}
				for offset := first; offset <= last; offset += f[0] * j {
					for i := 0; i < n-offset; i++ {
						if values[i].Sign() == 0 {
							continue
						}
						x := &values[i]
						if mult != 1 {
							x = term.Mul(x, &scale)
						}
						dst := &next[i+offset]
						if j%2 == 1 {
							dst.Sub(dst, x)
						} else {
							dst.Add(dst, x)
						}
					}
				}
			}
			values = next
		}
	}
	out := etaResult{Offset: shift, Coefficients: make([]string, n)}
	for i := range values {
		out.Coefficients[i] = values[i].String()
	}
	return out, nil
}

func etaPrimeTable(ctx context.Context, req etaRequest) (map[string]string, error) {
	s, err := etaExpansion(ctx, req)
	if err != nil {
		return nil, err
	}
	if s.Offset%24 != 0 {
		return nil, fmt.Errorf("prime-index coefficients require integral q-exponents")
	}
	primes := sieveSpan(2, uint64(max(req.Bound, 2)), sieveBase(uint64(req.Bound)))
	table := make(map[string]string, len(primes))
	for _, p := range primes {
		if int(p) > req.Bound {
			continue
		}
		value := "0"
		if i := int(p) - s.Offset/24; i >= 0 {
			value = s.Coefficients[i]
		}
		table[strconv.FormatUint(p, 10)] = value
	}
	return table, nil
}

var exactMFInteger = regexp.MustCompile("^[+-]?[0-9]{1,310}$")

func mfInteger(s string) (*big.Int, error) {
	if !exactMFInteger.MatchString(s) {
		return nil, fmt.Errorf("expected an exact decimal integer of at most 310 digits")
	}
	n, ok := new(big.Int).SetString(s, 10)
	if !ok {
		return nil, fmt.Errorf("invalid integer")
	}
	return n, nil
}

// Hensel lift on the simple residue class a_p, with both defining congruences checked.
func heckeUnitRoot(p, ap *big.Int, weight, eps, e int) (*big.Int, error) {
	if e < 1 || e > 8 || weight < 2 || weight > 10000 || (eps != 1 && eps != -1) || p.Cmp(big.NewInt(2)) < 0 {
		return nil, fmt.Errorf("invalid Hecke polynomial parameters")
	}
	modulus := new(big.Int).Exp(p, big.NewInt(int64(e)), nil)
	a := new(big.Int).Mod(ap, modulus)
	base := new(big.Int).Mod(a, p)
	if base.Sign() == 0 {
		return nil, fmt.Errorf("Ineligible · nonordinary prime (p divides a_p)")
	}
	det := new(big.Int)
	if weight-1 < e {
		det.Exp(p, big.NewInt(int64(weight-1)), nil)
		if eps < 0 {
			det.Neg(det)
		}
	}
	x := new(big.Int).Set(base)
	var f, der, inv big.Int
	polynomial := func() *big.Int { f.Sub(x, a); f.Mul(&f, x); return f.Add(&f, det) }
	for digits := 1; digits < e; digits *= 2 {
		der.Lsh(x, 1).Sub(&der, a)
		if inv.ModInverse(&der, modulus) == nil {
			return nil, fmt.Errorf("Hecke derivative is not a unit")
		}
		polynomial()
		f.Mul(&f, &inv)
		x.Sub(x, &f).Mod(x, modulus)
	}
	if f.Mod(polynomial(), modulus).Sign() != 0 || der.Mod(x, p).Cmp(base) != 0 {
		return nil, fmt.Errorf("Hecke polynomial root verification failed")
	}
	return x, nil
}

type heckeRequest struct {
	P            string `json:"p"`
	AP           string `json:"ap"`
	Level        string `json:"level"`
	Weight       int    `json:"weight"`
	Discriminant int    `json:"discriminant"`
	Exponent     int    `json:"exponent"`
	Assume       bool   `json:"assume"`
}

func validDiscriminant(d int) bool {
	if d == 1 {
		return true
	}
	if d == 0 || d < -1000000 || d > 1000000 {
		return false
	}
	if d&3 != 1 {
		if d%4 != 0 {
			return false
		}
		d /= 4
		if d&3 != 2 && d&3 != 3 {
			return false
		}
	}
	if d < 0 {
		d = -d
	}
	for j := 2; j*j <= d; j++ {
		if d%(j*j) == 0 {
			return false
		}
	}
	return true
}
func inspectHecke(r heckeRequest) (map[string]any, error) {
	p, err := mfInteger(r.P)
	if err != nil {
		return nil, err
	}
	ap, err := mfInteger(r.AP)
	if err != nil {
		return nil, err
	}
	level, err := mfInteger(r.Level)
	if err != nil {
		return nil, err
	}
	if p.Sign() <= 0 || p.BitLen() <= 64 && !p.ProbablyPrime(0) {
		return nil, fmt.Errorf("composite or below 2")
	}
	if p.BitLen() > 64 && !r.Assume {
		return nil, fmt.Errorf("confirm external primality verification for p ≥ 2⁶⁴")
	}
	if level.Sign() <= 0 || !validDiscriminant(r.Discriminant) || (r.Discriminant < 0) != (r.Weight%2 != 0) {
		return nil, fmt.Errorf("invalid level, weight or character")
	}
	var rem big.Int
	D := big.NewInt(int64(r.Discriminant))
	if rem.Mod(level, D).Sign() != 0 {
		return nil, fmt.Errorf("character conductor must divide the level")
	}
	if rem.Mod(level, p).Sign() == 0 {
		return nil, fmt.Errorf("Ineligible · level prime (p divides N)")
	}
	eps := 1
	if p.Bit(0) == 0 {
		if p.Cmp(big.NewInt(2)) != 0 {
			return nil, fmt.Errorf("expected a prime")
		}
		if r.Discriminant&7 == 3 || r.Discriminant&7 == 5 {
			eps = -1
		}
	} else {
		eps = big.Jacobi(D, p)
	}
	root, err := heckeUnitRoot(p, ap, r.Weight, eps, r.Exponent)
	if err != nil {
		return nil, err
	}
	return map[string]any{"root": root.String(), "eps": eps, "precision": r.Exponent}, nil
}

func serveModular(w http.ResponseWriter, r *http.Request) {
	parser := json.NewDecoder(http.MaxBytesReader(w, r.Body, 12288))
	parser.DisallowUnknownFields()
	var result any
	var err error
	if r.URL.Path == "/api/modular/eta" {
		var req etaRequest
		if parser.Decode(&req) != nil || parser.Decode(new(any)) != io.EOF {
			http.Error(w, "Invalid eta-product request", 400)
			return
		}
		result, err = etaExpansion(r.Context(), req)
	} else {
		var req heckeRequest
		if parser.Decode(&req) != nil || parser.Decode(new(any)) != io.EOF {
			http.Error(w, "Invalid unit-root request", 400)
			return
		}
		result, err = inspectHecke(req)
	}
	if r.Context().Err() != nil {
		return
	}
	if err != nil {
		http.Error(w, err.Error(), 422)
		return
	}
	w.Header().Set("Content-Type", "application/json")
	json.NewEncoder(w).Encode(result)
}
