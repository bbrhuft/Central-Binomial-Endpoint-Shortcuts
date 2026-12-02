package main

import (
	"fmt"
	"os"
	"syscall"
	"unsafe"
)

func openBrowser(url string) error {
	open, err := syscall.UTF16PtrFromString("open")
	if err != nil {
		return err
	}
	target, err := syscall.UTF16PtrFromString(url)
	if err != nil {
		return err
	}
	proc := syscall.NewLazyDLL("shell32.dll").NewProc("ShellExecuteW")
	result, _, _ := proc.Call(0, uintptr(unsafe.Pointer(open)), uintptr(unsafe.Pointer(target)), 0, 0, 1)
	if result <= 32 {
		return fmt.Errorf("Windows could not open the URL (ShellExecuteW code %d)", result)
	}
	return nil
}

// Lock one byte beyond supported file sizes for the lifetime of the handle.
func lockJournal(file *os.File) error {
	var position syscall.Overlapped
	position.OffsetHigh = 0x7fffffff
	proc := syscall.NewLazyDLL("kernel32.dll").NewProc("LockFileEx")
	ok, _, err := proc.Call(file.Fd(), 3, 0, 1, 0, uintptr(unsafe.Pointer(&position)))
	if ok == 0 {
		return fmt.Errorf("could not lock output journal: %w", err)
	}
	return nil
}
