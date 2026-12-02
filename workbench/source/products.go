package main

import (
	"context"
	"errors"
	"math/big"
	"math/bits"
)

// A block is a scalar, a product modulo t^3, or the entries (a,d,g)
// of a lower triangular matrix [a 0; g d]. Products are composed from
// left to right in time, so the later matrix acts on the left.
type block [3]big.Int

type blockKind int

const (
	scalar blockKind = iota
	taylor
	triangle
)

func (kind blockKind) dimensions() int {
	if kind == scalar {
		return 1
	}
	return 3
}

func (kind blockKind) identity() block {
	var b block
	b[0].SetInt64(1)
	if kind == triangle {
		b[1].SetInt64(1)
	}
	return b
}

func (kind blockKind) combine(early, late *block, modulus *big.Int) block {
	var b block
	b[0].Mul(&early[0], &late[0]).Mod(&b[0], modulus)
	var t big.Int
	switch kind {
	case taylor:
		b[1].Mul(&early[0], &late[1])
		t.Mul(&early[1], &late[0])
		b[1].Add(&b[1], &t).Mod(&b[1], modulus)
		b[2].Mul(&early[0], &late[2])
		t.Mul(&early[1], &late[1])
		b[2].Add(&b[2], &t)
		t.Mul(&early[2], &late[0])
		b[2].Add(&b[2], &t).Mod(&b[2], modulus)
	case triangle:
		b[1].Mul(&early[1], &late[1]).Mod(&b[1], modulus)
		b[2].Mul(&early[2], &late[1])
		t.Mul(&early[0], &late[2])
		b[2].Add(&b[2], &t).Mod(&b[2], modulus)
	}
	return b
}

// Batch inversion needs only one modular inverse. ok is false if any entry
// is a nonunit. The input values are treated as immutable.
func invertBatch(values []big.Int, modulus *big.Int) (inverses []big.Int, ok bool) {
	inverses = make([]big.Int, len(values))
	var product big.Int
	product.SetInt64(1)
	for i := range values {
		inverses[i].Set(&product)
		product.Mul(&product, &values[i]).Mod(&product, modulus)
	}
	if product.ModInverse(&product, modulus) == nil {
		return nil, false
	}
	for i := len(values) - 1; i >= 0; i-- {
		inverses[i].Mul(&inverses[i], &product).Mod(&inverses[i], modulus)
		product.Mul(&product, &values[i]).Mod(&product, modulus)
	}
	return inverses, true
}

// Pack nonnegative residues into fixed-width integer slots. The width
// accounts for every term in the largest convolution coefficient.
func packPolynomial(coefficients []big.Int, words int) *big.Int {
	data := make([]big.Word, words*len(coefficients))
	for i := range coefficients {
		copy(data[i*words:(i+1)*words], coefficients[i].Bits())
	}
	return new(big.Int).SetBits(data)
}

var errBlockUnits = errors.New("block interpolation requires unit differences")

// Return f(x),...,f(x+count-1) given f(0),...,f(n). Barycentric Lagrange
// interpolation on consecutive nodes reduces to one convolution per entry.
func shiftBlocks(ctx context.Context, values []block, x *big.Int, count int, kind blockKind, modulus *big.Int) ([]block, error) {
	if err := ctx.Err(); err != nil {
		return nil, err
	}
	n := len(values) - 1
	diffs := make([]big.Int, n+count)
	diffs[0].Sub(x, big.NewInt(int64(n))).Mod(&diffs[0], modulus)
	one := big.NewInt(1)
	for i := 1; i < len(diffs); i++ {
		diffs[i].Add(&diffs[i-1], one)
		if diffs[i].Cmp(modulus) == 0 {
			diffs[i].SetInt64(0)
		}
	}
	inverses, ok := invertBatch(diffs, modulus)
	if !ok {
		return nil, errBlockUnits
	}

	factorial := make([]big.Int, n+1)
	factorial[0].SetInt64(1)
	var k big.Int
	for i := 1; i <= n; i++ {
		factorial[i].Mul(&factorial[i-1], k.SetInt64(int64(i))).Mod(&factorial[i], modulus)
	}
	inverseFactorial := make([]big.Int, n+1)
	if inverseFactorial[n].ModInverse(&factorial[n], modulus) == nil {
		return nil, errBlockUnits
	}
	for i := n; i >= 1; i-- {
		inverseFactorial[i-1].Mul(&inverseFactorial[i], k.SetInt64(int64(i))).Mod(&inverseFactorial[i-1], modulus)
	}
	weights := make([]big.Int, n+1)
	for i := range weights {
		weights[i].Mul(&inverseFactorial[i], &inverseFactorial[n-i])
		if (n-i)%2 != 0 {
			weights[i].Neg(&weights[i])
		}
		weights[i].Mod(&weights[i], modulus)
	}

	window := make([]big.Int, count)
	window[0].SetInt64(1)
	for i := 0; i <= n; i++ {
		window[0].Mul(&window[0], &diffs[i]).Mod(&window[0], modulus)
	}
	for i := 1; i < count; i++ {
		window[i].Mul(&window[i-1], &diffs[n+i])
		window[i].Mul(&window[i], &inverses[i-1]).Mod(&window[i], modulus)
	}
	words := (2*modulus.BitLen() + bits.Len(uint(n+1)) + bits.UintSize - 1) / bits.UintSize
	inversePoly := packPolynomial(inverses, words)
	weighted := make([]big.Int, n+1)
	result := make([]block, count)
	var conv, coefficient big.Int
	for j := 0; j < kind.dimensions(); j++ {
		if err := ctx.Err(); err != nil {
			return nil, err
		}
		for i := range weighted {
			weighted[i].Mul(&weights[i], &values[i][j]).Mod(&weighted[i], modulus)
		}
		conv.Mul(packPolynomial(weighted, words), inversePoly)
		data := conv.Bits()
		for i := range result {
			offset := (n + i) * words
			coefficient.SetInt64(0)
			if offset < len(data) {
				coefficient.SetBits(data[offset:min(offset+words, len(data))])
			}
			r := &result[i][j]
			r.Mul(&coefficient, &window[i]).Mod(r, modulus)
		}
	}
	return result, nil
}

func blockStep(length, p uint64, degree int) uint64 {
	step := uint64(1)
	for next := uint64(2); uint64(degree)*next*next <= length && 4*uint64(degree)*next*next+next < p; next *= 2 {
		step = next
	}
	return step
}

// Adapt the Bostan-Gaudry-Schost matrix factorial to scalar and triangular
// products. leaf(j) is the polynomial transition at index j, starting at j=1.
// The conservative grid bound ensures the interpolation differences are units
// modulo p before the computation starts.
func blockProduct(ctx context.Context, length, p uint64, degree int, kind blockKind, modulus *big.Int, leaf func(uint64) block) (block, error) {
	total := kind.identity()
	if length == 0 {
		return total, nil
	}
	step := blockStep(length, p, degree)
	if step == 1 {
		for j := uint64(1); j <= length; j++ {
			if j&255 == 0 && ctx.Err() != nil {
				return block{}, ctx.Err()
			}
			v := leaf(j)
			total = kind.combine(&total, &v, modulus)
		}
		return total, nil
	}

	values := make([]block, degree+1)
	for i := range values {
		values[i] = leaf(uint64(i)*step + 1)
	}
	inverseStep := new(big.Int).ModInverse(new(big.Int).SetUint64(step), modulus)
	if inverseStep == nil {
		return block{}, errBlockUnits
	}
	for size := uint64(1); size < step; size *= 2 {
		n := len(values) - 1
		leftTail, err := shiftBlocks(ctx, values, big.NewInt(int64(n+1)), n, kind, modulus)
		if err != nil {
			return block{}, err
		}
		shift := new(big.Int).Mul(new(big.Int).SetUint64(size), inverseStep)
		shift.Mod(shift, modulus)
		right, err := shiftBlocks(ctx, values, shift, 2*n+1, kind, modulus)
		if err != nil {
			return block{}, err
		}
		left := append(values, leftTail...)
		values = make([]block, len(left))
		for i := range values {
			values[i] = kind.combine(&left[i], &right[i], modulus)
		}
	}

	blocks := int(length / step)
	if blocks > len(values) {
		tail, err := shiftBlocks(ctx, values, big.NewInt(int64(len(values))), blocks-len(values), kind, modulus)
		if err != nil {
			return block{}, err
		}
		values = append(values, tail...)
	}
	for i := 0; i < blocks; i++ {
		if i&255 == 0 && ctx.Err() != nil {
			return block{}, ctx.Err()
		}
		total = kind.combine(&total, &values[i], modulus)
	}
	for j := uint64(blocks)*step + 1; j <= length; j++ {
		v := leaf(j)
		total = kind.combine(&total, &v, modulus)
	}
	return total, nil
}

func fastIntervalProduct(ctx context.Context, first, last, p uint64, modulus *big.Int) (*big.Int, error) {
	if last < first || last-first < 4096 {
		return intervalProduct(ctx, first, last, modulus)
	}
	product, err := blockProduct(ctx, last-first+1, p, 1, scalar, modulus, func(index uint64) block {
		var b block
		b[0].SetUint64(first+index-1).Mod(&b[0], modulus)
		return b
	})
	return &product[0], err
}
