package main

import (
	"bufio"
	"bytes"
	"context"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"math/big"
	"os"
	"regexp"
	"slices"
	"strconv"
	"strings"
)

type savedRoute struct {
	Family   string     `json:"family"`
	Mode     string     `json:"mode"`
	Exponent int        `json:"exponent"`
	Series   seriesSpec `json:"series"`
}

type savedOptions struct {
	Primes      string      `json:"primes"`
	Filter      string      `json:"filter"`
	Research    string      `json:"research"`
	QuarterFull bool        `json:"quarterFull"`
	Threshold   int64       `json:"threshold"`
	Type        string      `json:"type"`
	A           savedRoute  `json:"a"`
	B           *savedRoute `json:"b"`
}

type savedSetup struct {
	Version int             `json:"version"`
	Setup   json.RawMessage `json:"setup"`
}

type span struct{ first, last uint64 }
type cursor struct {
	Span int    `json:"span"`
	Next uint64 `json:"next"`
}

type journalRecord struct {
	HitsOnly     bool             `json:"hitsOnly,omitempty"`
	Evaluated    int              `json:"evaluated,omitempty"`
	Testable     int              `json:"testable,omitempty"`
	MinValuation int              `json:"minValuation,omitempty"`
	RowFormat    string           `json:"rowFormat,omitempty"`
	Type         string           `json:"type"`
	Engine       string           `json:"engineVersion,omitempty"`
	SetupHash    string           `json:"setupSha256,omitempty"`
	Setup        json.RawMessage  `json:"savedSetup,omitempty"`
	Cursor       cursor           `json:"cursor"`
	Rows         []map[string]any `json:"rows,omitempty"`
}

var primeRange = regexp.MustCompile(`^[0-9]+(\.\.[0-9]+)?$`)

func readSpans(input string, limit uint64) ([]span, error) {
	var spans []span
	for _, s := range strings.FieldsFunc(input, func(c rune) bool { return c == ',' || c == ';' || c == ' ' || c == '\t' || c == '\n' || c == '\r' }) {
		if !primeRange.MatchString(s) {
			return nil, fmt.Errorf("invalid prime entry %q", s)
		}
		lo, hi, ok := strings.Cut(s, "..")
		if !ok {
			hi = lo
		}
		first, e1 := strconv.ParseUint(lo, 10, 64)
		last, e2 := strconv.ParseUint(hi, 10, 64)
		if e1 != nil || e2 != nil || first > last || last > limit {
			return nil, fmt.Errorf("native batch needs ordered ranges with endpoints ≤ %d", limit)
		}
		if last >= 3 {
			spans = append(spans, span{max(3, first), last})
		}
	}
	if len(spans) == 0 {
		return nil, fmt.Errorf("no prime inputs")
	}
	slices.SortFunc(spans, func(a, b span) int {
		if a.first < b.first {
			return -1
		}
		if a.first > b.first {
			return 1
		}
		return 0
	})
	merged := spans[:1]
	for _, s := range spans[1:] {
		prev := &merged[len(merged)-1]
		if s.first <= prev.last+1 {
			prev.last = max(prev.last, s.last)
		} else {
			merged = append(merged, s)
		}
	}
	return merged, nil
}

func sieveBase(maximum uint64) []uint64 {
	var primes []uint64
	for p := uint64(2); p*p <= maximum; p++ {
		prime := true
		for _, q := range primes {
			if q*q > p {
				break
			}
			if p%q == 0 {
				prime = false
				break
			}
		}
		if prime {
			primes = append(primes, p)
		}
	}
	return primes
}

func sieveSpan(first, last uint64, base []uint64) []uint64 {
	marked := make([]bool, last-first+1)
	for _, p := range base {
		if p*p > last {
			break
		}
		for q := max(p*p, (first+p-1)/p*p); q <= last; q += p {
			marked[q-first] = true
		}
	}
	var primes []uint64
	for i, composite := range marked {
		if !composite {
			primes = append(primes, first+uint64(i))
		}
	}
	return primes
}

func writeRecord(file *os.File, record journalRecord) error {
	if err := json.NewEncoder(file).Encode(record); err != nil {
		return err
	}
	return file.Sync()
}

func openJournal(path string, resume bool, header journalRecord, spans []span) (*os.File, cursor, error) {
	if !resume {
		f, err := os.OpenFile(path, os.O_CREATE|os.O_EXCL|os.O_RDWR, 0644)
		if err != nil {
			if errors.Is(err, os.ErrExist) {
				err = fmt.Errorf("%s exists. Use -resume with the same setup or choose a new output file", path)
			}
			return nil, cursor{}, err
		}
		if err := lockJournal(f); err != nil {
			f.Close()
			return nil, cursor{}, err
		}
		if err := writeRecord(f, header); err != nil {
			f.Close()
			return nil, cursor{}, err
		}
		return f, header.Cursor, nil
	}
	f, err := os.OpenFile(path, os.O_RDWR, 0644)
	if err != nil {
		return nil, cursor{}, err
	}
	fail := func(err error) (*os.File, cursor, error) { f.Close(); return nil, cursor{}, err }
	if err := lockJournal(f); err != nil {
		return fail(err)
	}
	reader := bufio.NewReader(f)
	var offset int64
	var current cursor
	for {
		line, err := reader.ReadBytes('\n')
		if err == io.EOF {
			if offset == 0 {
				return fail(fmt.Errorf("missing complete checkpoint header"))
			}
			if len(line) > 0 {
				if err := f.Truncate(offset); err != nil {
					return fail(err)
				}
			}
			break
		}
		if err != nil {
			return fail(err)
		}
		var record struct {
			Type         string
			Engine       string `json:"engineVersion"`
			SetupHash    string `json:"setupSha256"`
			HitsOnly     bool
			MinValuation int
			RowFormat    string
			Cursor       cursor
		}
		if err := json.Unmarshal(line, &record); err != nil {
			return fail(fmt.Errorf("invalid checkpoint record at byte %d", offset))
		}
		c := record.Cursor
		if offset == 0 {
			if record.Type != "header" || record.SetupHash != header.SetupHash || record.Engine != header.Engine || record.HitsOnly != header.HitsOnly || record.MinValuation != header.MinValuation || record.RowFormat != header.RowFormat || c != header.Cursor {
				return fail(fmt.Errorf("checkpoint belongs to a different setup or version"))
			}
		} else if record.Type != "batch" || c.Span < current.Span || c.Span > current.Span+1 ||
			c.Span > len(spans) || (c.Span == current.Span && c.Next <= current.Next) ||
			(c.Span < len(spans) && (c.Next < spans[c.Span].first || c.Next > spans[c.Span].last)) ||
			(c.Span == len(spans) && c.Next != 0) {
			return fail(fmt.Errorf("invalid next position in checkpoint at byte %d", offset))
		}
		current = c
		offset += int64(len(line))
	}
	if _, err := f.Seek(offset, io.SeekStart); err != nil {
		return fail(err)
	}
	return f, current, nil
}

func completeHeadless(row nativeRow, mode string, threshold int64, exponent int) map[string]any {
	p := row.Prime
	result := map[string]any{"p": strconv.FormatUint(p, 10), "method": row.Method, "primality": "Go math/big, deterministic below 2^64", "milliseconds": row.Millis, "timingSource": "Native"}
	if row.Error != "" {
		result["error"] = row.Error
		return result
	}
	if row.Series != nil {
		result["sum"], result["last"], result["m"] = row.Series.Sum, row.Series.Last, strconv.FormatUint(row.Series.Cutoff, 10)
		if mode == "sun-fourth" {
			exponent = 4
		}
		result["precision"] = exponent
	}
	if row.Euler != nil {
		result["eulerResidue"] = strconv.FormatUint(*row.Euler, 10)
	}
	if row.Binomial != "" {
		result["binomialModP4"] = row.Binomial
	}
	switch mode {
	case "series":
		result["status"] = "Evaluated"
	case "euler-windows":
		centered := int64(*row.Euler)
		if 2*centered > int64(p) {
			centered -= int64(p)
		}
		result["centeredResidue"] = strconv.FormatInt(centered, 10)
		result["status"] = "Outside window"
		if -threshold <= centered && centered <= threshold {
			result["status"] = "Hit"
		}
	default:
		var chi int64 = 1
		if p%8 == 3 || p%8 == 5 {
			chi = -1
		}
		prime := new(big.Int).SetUint64(p)
		p2 := new(big.Int).Mul(prime, prime)
		p3 := new(big.Int).Mul(p2, prime)
		p4 := new(big.Int).Mul(p3, prime)
		delta := new(big.Int)
		expected := uint64(0)
		if row.Euler != nil {
			expected = (*row.Euler * powerMod(4, p-2, p)) % p
		}
		switch mode {
		case "quarter-fourth":
			if row.Binomial == "" {
				result["status"] = "Control"
				result["predictedThirdDigit"] = strconv.FormatUint(expected, 10)
				return result
			}
			value, _ := new(big.Int).SetString(row.Binomial, 10)
			half := new(big.Int).SetUint64((p + 1) / 2)
			gauss := new(big.Int).Mul(value, half)
			gauss.Mod(gauss, prime)
			if gauss.Uint64() > p/2 {
				gauss.Sub(gauss, prime)
			}
			t := new(big.Int).Lsh(gauss, 1)
			root := new(big.Int).Set(t)
			var residual, derivative big.Int
			for i := 0; i < 2; i++ {
				residual.Sub(root, t).Mul(&residual, root).Add(&residual, prime)
				derivative.Lsh(root, 1).Sub(&derivative, t).ModInverse(&derivative, p4)
				residual.Mul(&residual, &derivative)
				root.Sub(root, &residual).Mod(root, p4)
			}
			divisor := new(big.Int).Exp(big.NewInt(2), new(big.Int).SetUint64((p-1)/2), p4)
			divisor.Mul(divisor, root).Mul(divisor, big.NewInt(chi)).ModInverse(divisor, p4)
			value.Mul(value, divisor).Mod(value, p4)
			result["normalizedBinomialModP4"] = value.String()
			result["gaussComponent"] = gauss.String()
			result["unitRootModP4"] = root.String()
			delta.Sub(value, big.NewInt(1))
		case "sun-fourth":
			// Equation (1.6) has (-2/p) on the Euler correction.
			minusTwo := chi
			if p%4 == 3 {
				minusTwo = -minusTwo
			}
			if minusTwo < 0 && expected > 0 {
				expected = p - expected
			}
			result["legendreMinusTwo"] = strconv.FormatInt(minusTwo, 10)
			delta.SetString(row.Series.Sum, 10)
			delta.Sub(delta, big.NewInt(chi))
		case "wolstenholme-digit":
			delta.SetString(row.Binomial, 10)
			delta.Sub(delta, big.NewInt(1))
		}
		delta.Mod(delta, p4)
		low, third := new(big.Int), new(big.Int)
		third.QuoRem(delta, p2, low)
		third.Mod(third, prime)
		if low.Sign() != 0 || third.Uint64() != expected {
			result["error"] = "published lower-precision check failed"
			return result
		}
		fourth := new(big.Int).Quo(delta, p3)
		result["thirdDigit"], result["fourthDigit"] = third.String(), fourth.String()
		if mode == "wolstenholme-digit" {
			result["status"] = "Nonzero digit"
			if fourth.Sign() == 0 {
				result["status"] = "Zero digit"
			}
		} else if expected != 0 {
			result["status"] = "Control"
		} else if fourth.Sign() == 0 {
			result["status"] = "Survives"
		} else {
			result["status"] = "Counterexample"
		}
	}
	return result
}

func keepsHit(status any) bool {
	switch status {
	case "Hit", "Zero digit", "Counterexample", "Survives":
		return true
	default:
		return false
	}
}

func selectedHeadlessRow(row map[string]any, comparison, hitsOnly bool, minValuation int) (keep, testable bool) {
	c, comparable := row["compare"].(map[string]any)
	precision, _ := c["precision"].(float64)
	testable = comparable && int(precision) >= minValuation
	if !hitsOnly {
		return true, testable
	}
	if !comparison {
		return row["error"] != nil || keepsHit(row["status"]), false
	}
	if row["status"] == "Error" {
		return true, false
	}
	if minValuation == 0 {
		return row["status"] == "Differs", testable
	}
	valuation, _ := c["valuation"].(float64)
	return testable && int(valuation) >= minValuation, testable
}

func runHeadless(ctx context.Context, setupPath, outputPath string, resume, hitsOnly bool, minValuation, workers int) error {
	data, err := os.ReadFile(setupPath)
	if err != nil {
		return err
	}
	if len(data) > 4_000_000 {
		return fmt.Errorf("saved setup is too large")
	}
	var setup savedSetup
	if err := json.Unmarshal(data, &setup); err != nil {
		return err
	}
	if setup.Version != 1 {
		return fmt.Errorf("expected a Workbench setup saved with Save setup")
	}
	var s savedOptions
	if err := json.Unmarshal(setup.Setup, &s); err != nil {
		return err
	}
	job := batchJob{Mode: s.Research, Full: s.QuarterFull}
	var series *seriesQuery
	var comparison *comparisonPlan
	limit := researchLimit(job.Mode)
	rowFormat := ""
	if job.Mode == "euler-windows" && (s.Threshold < 0 || s.Threshold > 10_000_000) {
		return fmt.Errorf("invalid Euler threshold")
	}
	if job.Mode == "sun-fourth" {
		series = sunSeries
	}
	if job.Mode == "" {
		limit = nativePrimeLimit
		if s.A.Family == "hyper" && s.A.Mode == "pair" && (s.Type == "" || s.Type == "none") {
			job.Mode = "series"
			series, err = prepareSeriesRoute(&s.A)
		} else {
			job.Mode = "custom"
			rowFormat = "comparison"
			comparison, err = newComparisonPlan(ctx, s, setup.Setup, workers)
		}
		if err != nil {
			return err
		}
	}
	if limit == 0 {
		return fmt.Errorf("unknown research preset %q", s.Research)
	}
	customComparison := comparison != nil && s.Type != "" && s.Type != "none"
	if hitsOnly && s.Research == "" && !customComparison {
		return fmt.Errorf("-hits-only requires a comparison or research preset")
	}
	if minValuation < 0 || minValuation > 8 || (minValuation > 0 && (!hitsOnly || !customComparison)) {
		return fmt.Errorf("-min-valuation requires -hits-only and a custom comparison, with a threshold from 1 to 8")
	}
	filter := uint64(0)
	if s.Filter != "" {
		var err error
		filter, err = strconv.ParseUint(s.Filter, 10, 64)
		if err != nil || filter < 2 {
			return fmt.Errorf("invalid prime filter")
		}
	}
	spans, err := readSpans(s.Primes, limit)
	if err != nil {
		return err
	}
	hash := sha256.Sum256(data)
	header := journalRecord{Type: "header", HitsOnly: hitsOnly, MinValuation: minValuation, RowFormat: rowFormat,
		Engine: releaseVersion, SetupHash: hex.EncodeToString(hash[:]),
		Setup: json.RawMessage(bytes.TrimSpace(data)), Cursor: cursor{0, spans[0].first}}
	file, current, err := openJournal(outputPath, resume, header, spans)
	if err != nil {
		return err
	}
	defer file.Close()
	base := sieveBase(spans[len(spans)-1].last)
	stop := func() error {
		fmt.Fprintln(os.Stderr, "Stopped. Run the same command with -resume to continue.")
		return nil
	}
	for current.Span < len(spans) {
		last := min(current.Next+4095, spans[current.Span].last)
		primes := sieveSpan(current.Next, last, base)
		var rows []map[string]any
		evaluated, testable := 0, 0
		for start := 0; start < len(primes); start += maxBatch {
			if ctx.Err() != nil {
				return stop()
			}
			job.Primes = nil
			for _, p := range primes[start:min(start+maxBatch, len(primes))] {
				if (filter == 0 || p%filter == 1) && (s.Research == "" || researcherEligible(p, job.Mode)) {
					job.Primes = append(job.Primes, p)
				}
			}
			var batch []map[string]any
			if comparison != nil {
				batch, err = comparison.evaluate(ctx, job.Primes)
			} else {
				native := evaluateBatch(ctx, job, series, workers)
				if ctx.Err() != nil {
					return stop()
				}
				batch = make([]map[string]any, len(native))
				for i, row := range native {
					batch[i] = completeHeadless(row, job.Mode, s.Threshold, s.A.Exponent)
				}
			}
			if ctx.Err() != nil {
				return stop()
			}
			if err != nil {
				return fmt.Errorf("comparison evaluator: %w", err)
			}
			for _, result := range batch {
				evaluated++
				keep, checked := selectedHeadlessRow(result, customComparison, hitsOnly, minValuation)
				if checked {
					testable++
				}
				if keep {
					rows = append(rows, result)
				}
			}
		}
		if ctx.Err() != nil {
			return stop()
		}
		next := cursor{current.Span, last + 1}
		if last == spans[current.Span].last {
			next = cursor{current.Span + 1, 0}
			if next.Span < len(spans) {
				next.Next = spans[next.Span].first
			}
		}
		if err := writeRecord(file, journalRecord{Type: "batch", Cursor: next, Rows: rows, Evaluated: evaluated, Testable: testable}); err != nil {
			return err
		}
		fmt.Fprintf(os.Stderr, "%d..%d  %d evaluated, %d rows checkpointed\n", current.Next, last, evaluated, len(rows))
		current = next
	}
	fmt.Fprintln(os.Stderr, "Sweep complete.")
	return nil
}
