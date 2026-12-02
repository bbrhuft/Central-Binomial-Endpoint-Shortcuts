package main

import (
	"context"
	"encoding/json"
	"os"
	"path/filepath"
	"testing"
)

func TestHeadlessCheckpointResume(t *testing.T) {
	dir := t.TempDir()
	setup := filepath.Join(dir, "setup.json")
	path := filepath.Join(dir, "out.jsonl")
	data := []byte("{\"version\":1,\"setup\":{\"primes\":\"5..257, 149, 2946901\",\"filter\":\"4\",\"research\":\"quarter-fourth\"}}")
	if err := os.WriteFile(setup, data, 0600); err != nil {
		t.Fatal(err)
	}
	ctx := context.Background()
	if err := runHeadless(ctx, setup, path, false, true, 0, 2); err != nil {
		t.Fatal(err)
	}
	file, err := os.Open(path)
	if err != nil {
		t.Fatal(err)
	}
	decoder := json.NewDecoder(file)
	var first, second journalRecord
	if decoder.Decode(&first) != nil || decoder.Decode(&second) != nil {
		t.Fatal("missing initial checkpoint")
	}
	cursorOffset := decoder.InputOffset()
	file.Close()
	if err := os.Truncate(path, cursorOffset); err != nil {
		t.Fatal(err)
	}
	tail, err := os.OpenFile(path, os.O_WRONLY|os.O_APPEND, 0600)
	if err != nil {
		t.Fatal(err)
	}
	_, _ = tail.WriteString("{\"type\":\"batch\"")
	tail.Close()
	if err := runHeadless(ctx, setup, path, true, false, 0, 2); err == nil {
		t.Fatal("resumed with a changed hits-only setting")
	}
	if err := runHeadless(ctx, setup, path, true, true, 0, 2); err != nil {
		t.Fatal(err)
	}
	file, err = os.Open(path)
	if err != nil {
		t.Fatal(err)
	}
	defer file.Close()
	decoder = json.NewDecoder(file)
	var got []string
	var count int
	for decoder.More() {
		var record journalRecord
		if err := decoder.Decode(&record); err != nil {
			t.Fatal(err)
		}
		count += record.Evaluated
		for _, row := range record.Rows {
			got = append(got, row["p"].(string)+"="+row["fourthDigit"].(string))
		}
	}
	if len(got) != 3 || got[0] != "149=67" || got[1] != "241=78" || got[2] != "2946901=2069705" || count != 26 {
		t.Fatalf("unexpected resumed result: %v, %d evaluations", got, count)
	}
}
