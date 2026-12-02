package main

import (
	"bytes"
	"context"
	"encoding/json"
	"flag"
	"fmt"
	"io"
	"log"
	"math/big"
	"math/bits"
	"net"
	"net/http"
	"os"
	"os/signal"
	"path/filepath"
	"runtime"
	"sync"
	"time"
)

const (
	htmlName     = "Central-Binomial-Endpoint-Workbench-Extended.html"
	quarterLimit = 100_000_000
	maxBatch     = 64
)

func powerMod(base, exp, p uint64) uint64 {
	result := uint64(1)
	for exp > 0 {
		if exp&1 != 0 {
			result = result * base % p
		}
		base = base * base % p
		exp >>= 1
	}
	return result
}

// Lehmer's quarter harmonic-sum congruence gives E_(p-3)
// from the first three coefficients of product(k+t), modulo p.
func eulerResidue(ctx context.Context, p uint64) (uint64, error) {
	reciprocal := ^uint64(0) / p
	reduce := func(n uint64) uint64 {
		// p is odd, so reciprocal is floor(2^64/p). The quotient
		// estimate is exact or one low, and n fits in uint64.
		quotient, _ := bits.Mul64(n, reciprocal)
		r := n - quotient*p
		if r >= p {
			r -= p
		}
		return r
	}
	a, b, c := uint64(1), uint64(0), uint64(0)
	for k := uint64(1); k <= (p-1)/4; k++ {
		if k&16383 == 0 {
			if err := ctx.Err(); err != nil {
				return 0, err
			}
		}
		c = reduce(k*c + b)
		b = reduce(k*b + a)
		a = reduce(k * a)
	}
	u := powerMod(a, p-2, p)
	h := reduce(b * u)
	harmonic := (reduce(h*h) + p - reduce(2*c*u)) % p
	return eulerFromQuarterHarmonic(harmonic, p), nil
}

func intervalProduct(ctx context.Context, first, last uint64, modulus *big.Int) (*big.Int, error) {
	var factor big.Int
	result := big.NewInt(1)
	for k := first; k <= last; {
		if (k-first)&16383 == 0 {
			if err := ctx.Err(); err != nil {
				return nil, err
			}
		}
		product := k
		k++
		if k <= last {
			product *= k
			k++
		}
		result.Mul(result, factor.SetUint64(product)).Mod(result, modulus)
	}
	return result, nil
}

func quarterBinomial(ctx context.Context, p uint64) (string, error) {
	q := (p - 1) / 4
	modulus := big.NewInt(int64(p))
	modulus.Mul(modulus, modulus).Mul(modulus, modulus)
	top, err := fastIntervalProduct(ctx, q+1, 2*q, p, modulus)
	if err != nil {
		return "", err
	}
	bottom, err := fastIntervalProduct(ctx, 1, q, p, modulus)
	if err != nil {
		return "", err
	}
	if bottom.ModInverse(bottom, modulus) == nil {
		return "", fmt.Errorf("noninvertible quarter factorial at p=%d", p)
	}
	return top.Mul(top, bottom).Mod(top, modulus).String(), nil
}

func evaluateBatch(ctx context.Context, job batchJob, series *seriesQuery, workers int) []nativeRow {
	results := make([]nativeRow, len(job.Primes))
	workers = min(workers, len(results))
	var wg sync.WaitGroup
	for offset := 0; offset < workers; offset++ {
		wg.Add(1)
		go func(offset int) {
			defer wg.Done()
			for i := offset; i < len(results) && ctx.Err() == nil; i += workers {
				results[i] = runNativeRow(ctx, job.Primes[i], job, series)
			}
		}(offset)
	}
	wg.Wait()
	return results
}

func workbenchHandler(host string, page []byte, workers int) http.HandlerFunc {
	busy := make(chan struct{}, 1)
	return func(w http.ResponseWriter, r *http.Request) {
		w.Header().Set("Cache-Control", "no-store")
		w.Header().Set("X-Content-Type-Options", "nosniff")
		if r.Host != host {
			http.Error(w, "Unexpected host", http.StatusForbidden)
			return
		}
		switch {
		case r.URL.Path == "/" && (r.Method == http.MethodGet || r.Method == http.MethodHead):
			w.Header().Set("Content-Type", "text/html; charset=utf-8")
			w.Header().Set("X-Frame-Options", "DENY")
			http.ServeContent(w, r, htmlName, time.Time{}, bytes.NewReader(page))
		case (r.URL.Path == "/api/evaluate" || r.URL.Path == "/api/modular/eta" || r.URL.Path == "/api/modular/root") && r.Method == http.MethodPost:
			if r.Header.Get("Origin") != "http://"+host || r.Header.Get("Content-Type") != "application/json" {
				http.Error(w, "Open the Workbench from its local address", http.StatusForbidden)
				return
			}
			select {
			case busy <- struct{}{}:
				defer func() { <-busy }()
			case <-r.Context().Done():
				return
			}
			if r.URL.Path != "/api/evaluate" {
				serveModular(w, r)
				return
			}
			var job batchJob
			parser := json.NewDecoder(http.MaxBytesReader(w, r.Body, 12288))
			parser.DisallowUnknownFields()
			if parser.Decode(&job) != nil || parser.Decode(new(any)) != io.EOF ||
				len(job.Primes) < 1 || len(job.Primes) > maxBatch {
				http.Error(w, "Expected 1 to 64 evaluation rows", http.StatusBadRequest)
				return
			}
			var series *seriesQuery
			if job.Mode == "series" && job.Series != nil {
				var err error
				series, err = parseSeries(*job.Series)
				if err != nil {
					http.Error(w, err.Error(), http.StatusBadRequest)
					return
				}
			} else if job.Mode == "sun-fourth" {
				series = sunSeries
			} else if researchLimit(job.Mode) == 0 {
				http.Error(w, "Unknown evaluation mode", http.StatusBadRequest)
				return
			}
			for _, p := range job.Primes {
				if (job.Mode != "series" && !researcherEligible(p, job.Mode)) ||
					(job.Mode == "series" && (p < 3 || p > nativePrimeLimit)) {
					http.Error(w, "One or more primes are outside the native evaluation domain", http.StatusBadRequest)
					return
				}
			}
			results := evaluateBatch(r.Context(), job, series, workers)
			if r.Context().Err() != nil {
				return
			}
			w.Header().Set("Content-Type", "application/json")
			if err := json.NewEncoder(w).Encode(results); err != nil && r.Context().Err() == nil {
				log.Print(err)
			}
		default:
			http.NotFound(w, r)
		}
	}
}

const releaseVersion = "2.4.0"

func run() error {
	noBrowser := flag.Bool("no-browser", false, "print the Workbench URL without opening the default browser")
	workers := flag.Int("workers", min(12, runtime.GOMAXPROCS(0)), "CPU workers for native sweeps")
	setup := flag.String("run", "", "run a saved Workbench setup without a browser")
	output := flag.String("output", "workbench-results.jsonl", "headless output and checkpoint file")
	resume := flag.Bool("resume", false, "continue a headless output file with the same setup")
	hitsOnly := flag.Bool("hits-only", false, "keep counterexamples or research hits, and errors")
	minValuation := flag.Int("min-valuation", 0, "with -hits-only for comparisons, keep rows with v_p(Left-Right) at least this threshold")
	flag.Parse()
	if *workers < 1 || *workers > maxBatch {
		return fmt.Errorf("workers must be between 1 and %d", maxBatch)
	}
	if *setup != "" {
		ctx, cancel := signal.NotifyContext(context.Background(), os.Interrupt)
		defer cancel()
		return runHeadless(ctx, *setup, *output, *resume, *hitsOnly, *minValuation, *workers)
	}
	exe, err := os.Executable()
	if err != nil {
		return err
	}
	page, err := os.ReadFile(filepath.Join(filepath.Dir(exe), htmlName))
	if err != nil {
		return fmt.Errorf("keep %s next to the executable: %w", htmlName, err)
	}
	head := []byte("<head>")
	if !bytes.Contains(page, head) {
		return fmt.Errorf("could not recognize %s", htmlName)
	}
	page = bytes.Replace(page, head, []byte(`<head><meta name="workbench-native" content="2.4">`), 1)
	listener, err := net.Listen("tcp4", "127.0.0.1:0")
	if err != nil {
		return err
	}
	defer listener.Close()
	host := listener.Addr().String()
	url := "http://" + host + "/"
	fmt.Printf("Central-Binomial Endpoint Workbench\nOpen %s\nNative workers: %d\nKeep this window open while running experiments. Ctrl+C stops the backend.\n", url, *workers)
	if !*noBrowser {
		if err := openBrowser(url); err != nil {
			log.Printf("Open the address above in your browser: %v", err)
		}
	}
	server := &http.Server{
		Handler:     workbenchHandler(host, page, *workers),
		ReadTimeout: 10 * time.Second, ReadHeaderTimeout: 5 * time.Second,
		IdleTimeout: 30 * time.Second, MaxHeaderBytes: 16 << 10,
	}
	return server.Serve(listener)
}

func main() {
	if err := run(); err != nil {
		fmt.Fprintln(os.Stderr, err)
		if runtime.GOOS == "windows" && flag.Lookup("run").Value.String() == "" {
			fmt.Fprintln(os.Stderr, "Press Enter to exit.")
			_, _ = fmt.Scanln()
		}
		os.Exit(1)
	}
}
