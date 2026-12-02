package main

import (
	"context"
	"math/big"
	"testing"
)

func TestPrimeCoefficientsAndInclusiveBound(t *testing.T) {
	table, err := etaPrimeTable(context.Background(), etaRequest{[][]int{{2, 4}, {4, 4}}, 13})
	if err != nil {
		t.Fatal(err)
	}
	want := map[string]string{"2": "0", "3": "-4", "5": "-2", "7": "24", "11": "-44", "13": "22"}
	if len(table) != len(want) {
		t.Fatal(table)
	}
	for p, a := range want {
		if table[p] != a {
			t.Fatal(p, table[p], a)
		}
	}
	fractional := etaRequest{[][]int{{1, 1}}, 4}
	f, err := etaExpansion(context.Background(), fractional)
	if err != nil || f.Offset != 1 || len(f.Coefficients) != 4 || f.Coefficients[0] != "1" || f.Coefficients[1] != "-1" {
		t.Fatal(f, err)
	}
	if _, err := etaPrimeTable(context.Background(), fractional); err == nil {
		t.Fatal("fractional offset accepted for prime coefficients")
	}
	for _, q := range []etaRequest{{[][]int{{1, 49}}, 10}, {[][]int{{0, 1}}, 10}, {nil, maxEtaBound + 1}} {
		if _, err := etaExpansion(context.Background(), q); err == nil {
			t.Fatal(q)
		}
	}
	empty, err := etaExpansion(context.Background(), etaRequest{[][]int{{240, 1}}, 1})
	if err != nil || len(empty.Coefficients) != 0 {
		t.Fatal(empty, err)
	}
}
func TestHeckeUnitRoot(t *testing.T) {
	r := heckeRequest{P: "5", AP: "-2", Level: "8", Weight: 4, Discriminant: 1, Exponent: 4}
	v, err := inspectHecke(r)
	if err != nil || v["root"] != "373" {
		t.Fatal(v, err)
	}
	for _, p := range []string{"2", "11", "21"} {
		bad := r
		bad.P = p
		bad.AP = "-44"
		if _, err = inspectHecke(bad); err == nil {
			t.Fatal(p)
		}
	}
	bad := r
	bad.Discriminant = -4
	if _, err = inspectHecke(bad); err == nil {
		t.Fatal("parity mismatch accepted")
	}
	// Synthetic local polynomial with nontrivial character at 2.
	r = heckeRequest{P: "2", AP: "3", Level: "5", Weight: 2, Discriminant: 5, Exponent: 8}
	v, err = inspectHecke(r)
	if err != nil || v["eps"] != -1 {
		t.Fatal(v, err)
	}
	x, _ := new(big.Int).SetString(v["root"].(string), 10)
	if x.Bit(0) == 0 || new(big.Int).Mod(new(big.Int).Sub(new(big.Int).Mul(x, new(big.Int).Sub(x, big.NewInt(3))), big.NewInt(2)), big.NewInt(256)).Sign() != 0 {
		t.Fatal(x)
	}
	p := new(big.Int).Lsh(big.NewInt(1), 256)
	p.Sub(p, new(big.Int).Lsh(big.NewInt(1), 32)).Sub(p, big.NewInt(977))
	r.P = p.String()
	if _, err = inspectHecke(r); err == nil {
		t.Fatal("missing external verification")
	}
	r.Assume = true
	if _, err = inspectHecke(r); err != nil {
		t.Fatal(err)
	}
}
