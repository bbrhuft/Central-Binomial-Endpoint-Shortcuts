package main

import (
	"context"
	"crypto/rand"
	_ "embed"
	"encoding/binary"
	"encoding/json"
	"fmt"
	"strconv"
	"sync"
	"time"

	"github.com/dop251/goja"
)

//go:embed compare_engine.js
var comparisonSource string

var compileComparison = sync.OnceValues(func() (*goja.Program, error) {
	return goja.Compile("workbench-comparison.js", comparisonSource, false)
})

type comparisonWorker struct {
	runtime *goja.Runtime
	eval    goja.Callable
}

type comparisonPlan struct {
	workers []comparisonWorker
	a, b    *seriesQuery
}

func newComparisonWorker(program *goja.Program, raw json.RawMessage, primes func(string) (string, error)) (comparisonWorker, error) {
	vm := goja.New()
	start := time.Now()
	if err := vm.Set("performance", map[string]any{"now": func() float64 { return float64(time.Since(start)) / float64(time.Millisecond) }}); err != nil {
		return comparisonWorker{}, err
	}
	randomWords := func(call goja.FunctionCall) goja.Value {
		array := call.Argument(0).ToObject(vm)
		length := int(array.Get("length").ToInteger())
		if length < 0 || length > 4096 {
			panic(vm.NewTypeError("unsupported random word count"))
		}
		buf := make([]byte, length*4)
		if _, err := rand.Read(buf); err != nil {
			panic(vm.NewGoError(err))
		}
		for i := 0; i < length; i++ {
			if err := array.Set(strconv.Itoa(i), binary.LittleEndian.Uint32(buf[i*4:])); err != nil {
				panic(vm.NewGoError(err))
			}
		}
		return array
	}
	if err := vm.Set("crypto", map[string]any{"getRandomValues": randomWords}); err != nil {
		return comparisonWorker{}, err
	}
	if err := vm.Set("nativeEtaPrimes", primes); err != nil {
		return comparisonWorker{}, err
	}
	if err := vm.Set("nativeHeckeRoot", func(prime, trace string, k, eps, e int) (string, error) {
		p, err := mfInteger(prime)
		if err != nil {
			return "", err
		}
		ap, err := mfInteger(trace)
		if err != nil {
			return "", err
		}
		x, err := heckeUnitRoot(p, ap, k, eps, e)
		if err != nil {
			return "", err
		}
		return x.String(), nil
	}); err != nil {
		return comparisonWorker{}, err
	}
	if _, err := vm.RunProgram(program); err != nil {
		return comparisonWorker{}, err
	}
	prepare, ok := goja.AssertFunction(vm.Get("prepareHeadlessSetup"))
	if !ok {
		return comparisonWorker{}, fmt.Errorf("missing headless setup bridge")
	}
	if _, err := prepare(goja.Undefined(), vm.ToValue(string(raw))); err != nil {
		return comparisonWorker{}, fmt.Errorf("invalid comparison setup: %w", err)
	}
	evaluate, ok := goja.AssertFunction(vm.Get("evaluateHeadlessPrime"))
	if !ok {
		return comparisonWorker{}, fmt.Errorf("missing headless evaluation bridge")
	}
	return comparisonWorker{vm, evaluate}, nil
}

func prepareSeriesRoute(route *savedRoute) (*seriesQuery, error) {
	if route == nil || route.Family != "hyper" {
		return nil, nil
	}
	spec := route.Series
	spec.Digits = route.Exponent
	return parseSeries(spec)
}

func newComparisonPlan(ctx context.Context, setup savedOptions, raw json.RawMessage, workers int) (*comparisonPlan, error) {
	a, err := prepareSeriesRoute(&setup.A)
	if err != nil {
		return nil, err
	}
	var b *seriesQuery
	if setup.Type == "query" {
		b, err = prepareSeriesRoute(setup.B)
		if err != nil {
			return nil, err
		}
	}
	program, err := compileComparison()
	if err != nil {
		return nil, err
	}
	plan := &comparisonPlan{a: a, b: b, workers: make([]comparisonWorker, workers)}
	// Every worker prepares the same immutable setup; expand its eta product once.
	var cached string
	primes := func(raw string) (string, error) {
		if cached != "" {
			return cached, nil
		}
		var req etaRequest
		if err := json.Unmarshal([]byte(raw), &req); err != nil {
			return "", err
		}
		table, err := etaPrimeTable(ctx, req)
		if err != nil {
			return "", err
		}
		data, err := json.Marshal(table)
		if err != nil {
			return "", err
		}
		cached = string(data)
		return cached, nil
	}
	for i := range plan.workers {
		plan.workers[i], err = newComparisonWorker(program, raw, primes)
		if err != nil {
			return nil, err
		}
	}
	return plan, nil
}

func nativeSeriesInput(ctx context.Context, p uint64, q *seriesQuery) map[string]any {
	r := evaluateSeries(ctx, q, p)
	return map[string]any{"error": r.Error, "method": r.Method, "milliseconds": r.Millis,
		"series": map[string]string{"m": strconv.FormatUint(r.Cutoff, 10), "sum": r.Sum, "last": r.Last}}
}

func (w comparisonWorker) one(ctx context.Context, plan *comparisonPlan, p uint64) (map[string]any, error) {
	data := make(map[string]any, 2)
	if plan.a != nil {
		data["a"] = nativeSeriesInput(ctx, p, plan.a)
	}
	if ctx.Err() != nil {
		return nil, ctx.Err()
	}
	if plan.b != nil {
		data["b"] = nativeSeriesInput(ctx, p, plan.b)
	}
	if ctx.Err() != nil {
		return nil, ctx.Err()
	}
	value, err := w.eval(goja.Undefined(), w.runtime.ToValue(strconv.FormatUint(p, 10)), w.runtime.ToValue(data))
	if err != nil {
		return nil, err
	}
	var row map[string]any
	if err := json.Unmarshal([]byte(value.String()), &row); err != nil {
		return nil, err
	}
	return row, nil
}

func (plan *comparisonPlan) evaluate(parent context.Context, primes []uint64) ([]map[string]any, error) {
	ctx, cancel := context.WithCancel(parent)
	defer cancel()
	rows := make([]map[string]any, len(primes))
	count := min(len(plan.workers), len(primes))
	var wg sync.WaitGroup
	fail := make(chan error, 1)
	for offset := 0; offset < count; offset++ {
		wg.Add(1)
		go func(offset int) {
			defer wg.Done()
			w := plan.workers[offset]
			done := make(chan struct{})
			stop := context.AfterFunc(ctx, func() { w.runtime.Interrupt(ctx.Err()); close(done) })
			defer func() {
				if !stop() {
					<-done
				}
				w.runtime.ClearInterrupt()
			}()
			for i := offset; i < len(primes) && ctx.Err() == nil; i += count {
				row, err := w.one(ctx, plan, primes[i])
				if err != nil {
					select {
					case fail <- err:
					default:
					}
					cancel()
					return
				}
				rows[i] = row
			}
		}(offset)
	}
	wg.Wait()
	select {
	case err := <-fail:
		return nil, err
	default:
		return rows, ctx.Err()
	}
}
