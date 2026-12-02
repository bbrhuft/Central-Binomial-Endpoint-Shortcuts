package main

import (
	"context"
	"encoding/json"
	"math/big"
	"os"
	"path/filepath"
	"reflect"
	"strconv"
	"strings"
	"testing"
)

func TestSegmentedSeriesAtCutoffCeiling(t *testing.T) {
	const p = 400000009
	const m = seriesCutoffLimit
	spec := seriesSpec{Alpha: "1/2,1", Beta: "-1/2", Z: "2", Weight: "1", Cutoff: strconv.Itoa(m), Digits: 4}
	q, err := parseSeries(spec)
	if err != nil {
		t.Fatal(err)
	}
	got := evaluateSeries(context.Background(), q, p)
	if got.Error != "" || !strings.Contains(got.Method, "split at singular steps") {
		t.Fatalf("expected split BGS: %+v", got)
	}
	M := new(big.Int).Exp(big.NewInt(p), big.NewInt(4), nil)
	x := new(big.Int).Exp(big.NewInt(2), big.NewInt(m), M)
	last := new(big.Int).Mul(x, big.NewInt(1-2*m))
	last.Mod(last, M)
	// The exact rational term is (1−2k)2^k, which has a closed sum.
	sum := new(big.Int).Mul(x, big.NewInt(2*(3-2*m)))
	sum.Sub(sum, big.NewInt(5)).Mod(sum, M)
	if got.Sum != sum.String() || got.Last != last.String() {
		t.Fatalf("wrong residues: got %+v, want S=%s and T=%s", got, sum, last)
	}
	t.Logf("%d terms at p=%d checked against closed form in %.0f ms", m+1, p, got.Millis)
}

func TestSegmentedSeriesRecoversAfterZeroResidue(t *testing.T) {
	for _, test := range []struct {
		spec seriesSpec
		p    uint64
	}{
		{seriesSpec{Alpha: "1/3,1", Beta: "2/3", Z: "2", Weight: "3,1/2", Cutoff: "702", Digits: 1}, 1009},
		// Multiplication by z=p makes terms vanish early. At k=5 the
		// denominator contains p^5 and the term becomes a unit again.
		{seriesSpec{Alpha: "1", Beta: "371289", Z: "13", Weight: "1,-1,2", Cutoff: "6", Digits: 2}, 13},
	} {
		q, err := parseSeries(test.spec)
		if err != nil {
			t.Fatal(err)
		}
		m, _ := q.endpoint(test.p)
		prime := new(big.Int).SetUint64(test.p)
		M := new(big.Int).Exp(prime, big.NewInt(int64(q.digits)), nil)
		endpoint := evaluateSeries(context.Background(), q, test.p)
		if endpoint.Error != "" {
			t.Fatal(endpoint.Error)
		}
		// The rational reference never drops any p-adic digits.
		term, sum := big.NewRat(1, 1), new(big.Rat)
		for k := uint64(0); k <= m; k++ {
			if k != 0 {
				j := big.NewRat(int64(k-1), 1)
				term.Mul(term, q.z).Quo(term, big.NewRat(int64(k), 1))
				for _, a := range q.alpha {
					term.Mul(term, new(big.Rat).Add(j, a))
				}
				for _, b := range q.beta {
					term.Quo(term, new(big.Rat).Add(j, b))
				}
			}
			var weight big.Rat
			for i := len(q.weight) - 1; i >= 0; i-- {
				weight.Mul(&weight, big.NewRat(int64(k), 1)).Add(&weight, q.weight[i])
			}
			sum.Add(sum, weight.Mul(&weight, term))
		}
		reduce := func(x *big.Rat) string {
			i := new(big.Int).ModInverse(x.Denom(), M)
			if i == nil {
				t.Fatal("reference has a nonunit denominator")
			}
			return i.Mul(i, x.Num()).Mod(i, M).String()
		}
		if endpoint.Sum != reduce(sum) || endpoint.Last != reduce(term) {
			t.Fatalf("p=%d failed at the later singular index: %+v", test.p, endpoint)
		}
	}
}

func TestCustomHeadlessHitsAndThreshold(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "setup.json")
	raw := []byte(`{"version":1,"setup":{"primes":"5..257","filter":"4","type":"expr","a":{"family":"hyper","cut":"custom","mode":"pair","exponent":3,"series":{"alpha":"1/2","beta":"","z":"1/2","cutoff":"1/2","weight":"1"}},"left":"S","right":"chi","shiftA":0,"shiftB":0}}`)
	if err := os.WriteFile(path, raw, 0600); err != nil {
		t.Fatal(err)
	}
	ctx := context.Background()
	disagreements := filepath.Join(dir, "disagreements.jsonl")
	jumps := filepath.Join(dir, "jumps.jsonl")
	if err := runHeadless(ctx, path, disagreements, false, true, 0, 3); err != nil {
		t.Fatal(err)
	}
	if err := runHeadless(ctx, path, jumps, false, true, 3, 3); err != nil {
		t.Fatal(err)
	}
	if err := runHeadless(ctx, path, jumps, true, true, 2, 3); err == nil {
		t.Fatal("resumed with a changed threshold")
	}
	if err := runHeadless(ctx, path, jumps, true, true, 3, 3); err != nil {
		t.Fatal(err)
	}
	all := func(name string) (journalRecord, journalRecord) {
		f, err := os.Open(name)
		if err != nil {
			t.Fatal(err)
		}
		defer f.Close()
		d := json.NewDecoder(f)
		var header, batch journalRecord
		if d.Decode(&header) != nil || d.Decode(&batch) != nil || d.More() {
			t.Fatal("unexpected journal structure")
		}
		if batch.Evaluated != 25 || batch.Testable != 25 {
			t.Fatalf("wrong counts: %+v", batch)
		}
		return header, batch
	}
	_, diff := all(disagreements)
	if len(diff.Rows) != 23 {
		t.Fatalf("wrong disagreement count: %d", len(diff.Rows))
	}
	for _, r := range diff.Rows {
		if r["status"] != "Differs" {
			t.Fatalf("incorrect hit: %+v", r)
		}
	}
	h, result := all(jumps)
	if h.MinValuation != 3 || h.RowFormat != "comparison" {
		t.Fatalf("lost journal mode: %+v", h)
	}
	var retained []any
	for _, r := range result.Rows {
		retained = append(retained, r["p"])
		if r["compare"].(map[string]any)["valuationExact"] != false {
			t.Fatalf("agreement above precision was not marked as a lower bound: %+v", r)
		}
	}
	if !reflect.DeepEqual(retained, []any{"149", "241"}) {
		t.Fatalf("wrong valuation hits: %v", retained)
	}
}

func TestHeadlessComparisonBetweenTwoQueryTypes(t *testing.T) {
	ctx := context.Background()
	raw := json.RawMessage(`{"primes":"13,29","filter":"4","type":"query","a":{"family":"quarter","cut":"quarter","mode":"pair","exponent":2},"b":{"family":"hyper","cut":"custom","mode":"pair","exponent":2,"series":{"alpha":"1/2","beta":"","z":"1","cutoff":"1/4","weight":"1"}},"left":"S+T","right":"S2+T2"}`)
	var s savedOptions
	if err := json.Unmarshal(raw, &s); err != nil {
		t.Fatal(err)
	}
	plan, err := newComparisonPlan(context.Background(), s, raw, 2)
	if err != nil {
		t.Fatal(err)
	}
	rows, err := plan.evaluate(ctx, []uint64{13, 29})
	if err != nil {
		t.Fatal(err)
	}
	for _, row := range rows {
		if row["status"] != "Agrees" {
			t.Fatalf("curated and native routes disagree: %+v", row)
		}
	}
}
