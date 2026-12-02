package main

import (
	"context"
	"fmt"
	"math/big"
	"slices"
)

const maxSingularSteps = 256

type seriesRecurrence struct {
	query                  *seriesQuery
	p                      uint64
	prime, modulus         *big.Int
	weights, powers        []big.Int
	numerator, denominator *big.Int
	unitNumerator          *big.Int
	argumentOrder          int64
}

func newSeriesRecurrence(q *seriesQuery, p uint64, modulus *big.Int, weights []big.Int) seriesRecurrence {
	prime := new(big.Int).SetUint64(p)
	n, d := ratioConstants(q)
	unit := new(big.Int).Set(n)
	order := int64(0)
	if unit.Sign() != 0 {
		order = stripPrimeFactors(unit, prime)
	}
	powers := make([]big.Int, q.digits)
	powers[0].SetInt64(1)
	for i := 1; i < len(powers); i++ {
		powers[i].Mul(&powers[i-1], prime)
	}
	return seriesRecurrence{q, p, prime, modulus, weights, powers, n, d, unit, order}
}

// The effective length ends before the first exact zero of the numerator.
func seriesLength(q *seriesQuery, m uint64) uint64 {
	if q.z.Sign() == 0 {
		return 0
	}
	var end big.Int
	for _, a := range q.alpha {
		if a.IsInt() && a.Sign() <= 0 {
			end.Neg(a.Num())
			if end.IsUint64() {
				m = min(m, end.Uint64())
			}
		}
	}
	return m
}

func (r *seriesRecurrence) roots(params []*big.Rat) []uint64 {
	var root, inverse big.Int
	roots := make([]uint64, len(params))
	for i, b := range params {
		inverse.ModInverse(b.Denom(), r.prime)
		root.Mul(b.Num(), &inverse).Neg(&root).Add(&root, big.NewInt(1)).Mod(&root, r.prime)
		roots[i] = root.Uint64()
		if roots[i] == 0 {
			roots[i] = r.p
		}
	}
	return roots
}

func singularSteps(roots []uint64, p, m uint64) ([]uint64, bool) {
	seen := make(map[uint64]struct{})
	for _, root := range roots {
		for k := root; k <= m; k += p {
			seen[k] = struct{}{}
			if len(seen) > maxSingularSteps {
				return nil, false
			}
		}
	}
	steps := make([]uint64, 0, len(seen))
	for k := range seen {
		steps = append(steps, k)
	}
	slices.Sort(steps)
	return steps, true
}

func (r *seriesRecurrence) factors(index uint64, numerator, reduction *big.Int, n, d *big.Int) {
	var k big.Int
	k.SetUint64(index - 1)
	n.Set(numerator)
	ratioFactors(n, &k, r.query.alpha, reduction)
	d.Mul(r.denominator, k.SetUint64(index))
	ratioFactors(d, k.SetUint64(index-1), r.query.beta, reduction)
}

func (r *seriesRecurrence) product(ctx context.Context, first, last uint64, numerator *big.Int, withSum bool) (ratio, subtotal *big.Int, usedBGS bool, err error) {
	q, modulus := r.query, r.modulus
	leaf := func(index uint64) block {
		var transition block
		k := first + index - 1
		r.factors(k, numerator, modulus, &transition[0], &transition[1])
		transition[0].Mod(&transition[0], modulus)
		transition[1].Mod(&transition[1], modulus)
		if withSum {
			weightAt(&transition[2], new(big.Int).SetUint64(k), r.weights, modulus)
			transition[2].Mul(&transition[2], &transition[0]).Mod(&transition[2], modulus)
		}
		return transition
	}
	degree := len(q.alpha)
	if withSum {
		degree += len(r.weights) - 1
	}
	degree = max(degree, len(q.beta)+1)
	length := last - first + 1
	product, err := blockProduct(ctx, length, r.p, degree, triangle, modulus, leaf)
	if err != nil {
		return nil, nil, false, err
	}
	inverse := new(big.Int).ModInverse(&product[1], modulus)
	if inverse == nil {
		return nil, nil, false, fmt.Errorf("nonunit denominator in matrix product")
	}
	ratio = new(big.Int).Mul(&product[0], inverse)
	ratio.Mod(ratio, modulus)
	subtotal = new(big.Int).Mul(&product[2], inverse)
	subtotal.Mod(subtotal, modulus)
	return ratio, subtotal, blockStep(length, r.p, degree) > 1, nil
}

func stripPrimeFactors(x, p *big.Int) int64 {
	var quotient, remainder big.Int
	order := int64(0)
	for {
		quotient.QuoRem(x, p, &remainder)
		if remainder.Sign() != 0 {
			return order
		}
		x.Set(&quotient)
		order++
	}
}

type seriesState struct {
	unit, sum big.Int
	order     int64
}

func (r *seriesRecurrence) residue(unit *big.Int, order int64) *big.Int {
	last := new(big.Int)
	if order < int64(len(r.powers)) {
		last.Mul(unit, &r.powers[order]).Mod(last, r.modulus)
	}
	return last
}

func (r *seriesRecurrence) step(state *seriesState, k uint64) error {
	var n, d, w, index big.Int
	r.factors(k, r.numerator, nil, &n, &d)
	state.order += stripPrimeFactors(&n, r.prime) - stripPrimeFactors(&d, r.prime)
	if state.order < 0 {
		return fmt.Errorf("term %d is not p-integral", k)
	}
	if d.ModInverse(&d, r.modulus) == nil {
		return fmt.Errorf("noninvertible unit denominator")
	}
	state.unit.Mul(&state.unit, &n).Mul(&state.unit, &d).Mod(&state.unit, r.modulus)
	weightAt(&w, index.SetUint64(k), r.weights, r.modulus)
	w.Mul(&w, r.residue(&state.unit, state.order))
	state.sum.Add(&state.sum, &w).Mod(&state.sum, r.modulus)
	return nil
}

// On an interval free of shifted factorial roots, only z can change the
// valuation. If z is divisible by p, at most e terms on this interval survive.
func (r *seriesRecurrence) advance(ctx context.Context, state *seriesState, first, last uint64) (bool, error) {
	if err := ctx.Err(); err != nil {
		return false, err
	}
	for r.argumentOrder > 0 && first <= last && state.order < int64(len(r.powers)) {
		if err := r.step(state, first); err != nil {
			return false, err
		}
		first++
	}
	if first > last {
		return false, nil
	}
	withSum := state.order < int64(len(r.powers))
	ratio, subtotal, bgs, err := r.product(ctx, first, last, r.unitNumerator, withSum)
	if err != nil {
		return false, err
	}
	if withSum {
		subtotal.Mul(subtotal, r.residue(&state.unit, state.order))
		state.sum.Add(&state.sum, subtotal).Mod(&state.sum, r.modulus)
	}
	state.unit.Mul(&state.unit, ratio).Mod(&state.unit, r.modulus)
	state.order += int64(last-first+1) * r.argumentOrder
	return bgs, nil
}

func (r *seriesRecurrence) direct(ctx context.Context, m uint64) (*big.Int, *big.Int, string, error) {
	var state seriesState
	state.unit.SetInt64(1)
	state.sum.Set(&r.weights[0])
	for k := uint64(1); k <= m; k++ {
		if k&255 == 0 && ctx.Err() != nil {
			return nil, nil, "", ctx.Err()
		}
		if err := r.step(&state, k); err != nil {
			return nil, nil, "", err
		}
	}
	return &state.sum, r.residue(&state.unit, state.order), "Native valuation-tracking recurrence", nil
}

func (r *seriesRecurrence) evaluate(ctx context.Context, m uint64) (*big.Int, *big.Int, string, error) {
	var state seriesState
	state.unit.SetInt64(1)
	state.sum.Set(&r.weights[0])
	if m == 0 {
		return &state.sum, &state.unit, "Initial or terminating term", nil
	}
	denominatorRoots := append(r.roots(r.query.beta), r.p)
	nonunit := slices.ContainsFunc(denominatorRoots, func(k uint64) bool { return k <= m })
	if !nonunit {
		ratio, subtotal, bgs, err := r.product(ctx, 1, m, r.numerator, true)
		if err == errBlockUnits && m <= singularCutoffLimit {
			return r.direct(ctx, m)
		}
		if err != nil {
			return nil, nil, "", err
		}
		state.sum.Add(&state.sum, subtotal).Mod(&state.sum, r.modulus)
		method := "Native direct matrix product"
		if bgs {
			method = "BGS block product"
		}
		return &state.sum, ratio, method, nil
	}
	roots := append(denominatorRoots, r.roots(r.query.alpha)...)
	steps, ok := singularSteps(roots, r.p, m)
	if !ok {
		if m <= singularCutoffLimit {
			return r.direct(ctx, m)
		}
		return nil, nil, "", fmt.Errorf("Requires at most %d singular steps for cutoffs above %d", maxSingularSteps, singularCutoffLimit)
	}
	method := "Segmented valuation-tracking product"
	first := uint64(1)
	for _, k := range append(steps, m+1) {
		bgs, err := r.advance(ctx, &state, first, k-1)
		if err == errBlockUnits && m <= singularCutoffLimit {
			return r.direct(ctx, m)
		}
		if err != nil {
			return nil, nil, "", err
		}
		if bgs {
			method = "BGS block products split at singular steps"
		}
		if k <= m {
			if err := r.step(&state, k); err != nil {
				return nil, nil, "", err
			}
			first = k + 1
		}
	}
	return &state.sum, r.residue(&state.unit, state.order), method, nil
}
