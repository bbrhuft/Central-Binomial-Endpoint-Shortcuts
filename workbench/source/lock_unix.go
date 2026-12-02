//go:build !windows

package main

import (
	"fmt"
	"os"
	"syscall"
)

func lockJournal(file *os.File) error {
	if err := syscall.Flock(int(file.Fd()), syscall.LOCK_EX|syscall.LOCK_NB); err != nil {
		return fmt.Errorf("could not lock output journal: %w", err)
	}
	return nil
}
