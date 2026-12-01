# 빌드: make   실행: make run   정리: make clean
CC     = gcc
CFLAGS = -std=c99 -O2 -Wall -Wextra -pedantic
LDLIBS = -lm

gp_qb: gp_qb.c
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

run: gp_qb
	./gp_qb

clean:
	rm -f gp_qb

.PHONY: run clean
