CC      ?= gcc
CFLAGS  ?= -O3 -march=native -Wall -Wextra
LDLIBS  ?= -lm

xp_symreg_d128: xp_symreg_d128.c
	$(CC) $(CFLAGS) $< -o $@ $(LDLIBS)

run: xp_symreg_d128
	./xp_symreg_d128

clean:
	rm -f xp_symreg_d128 xp_symreg_d128.exe

.PHONY: run clean
