# XPv4 D=128 on the symbolic-regression lifting

**Search a 2^20-equation analytic genome by correlation at D = 128** on the
XPv4 page hierarchy, against a brute-force FP32 oracle.

Each candidate law (damped oscillator, Lorentzian, Planck-like, modulated wave)
is evaluated on 128 probe points, mean-centred and normalized to norm `sqrt(128)`,
then indexed in pages of 256 and chunks of 16 (page-clustered: one family per
page with a shared prototype and a small within-page jitter, so the boxes are
tight). A noisy observation of a hidden law is matched against the index by dot
product, which equals the Pearson R because both sides are centred and unit-norm.

XPv4 prunes with the exact dual bound

```
UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
```

both provably `>= max_t <Q,K_t>`, so the returned argmax is exact.

## Measured on this machine (i7-7660U, 2 cores, WSL Ubuntu, gcc 13.3)

`NOISE=0.25 DP=3 DC=1`:

```
Build+index: 13882.1 ms (D=128, N=1048576, pages=4096, noise=0.25)
Brute: arg=721580 R_best=0.97197 | true id 123456: R=0.97196 rank=6663/1048576 (929.3 ms)
XPv4: 99.7 ms | arg=721580 match=1 | chunks 13462/65536 (20.541%) | bounds 0 viol
RESULT: PASS
exit 0
```

- **Exact search**: `match=1`, XPv4 returns the brute-force argmax.
- **Pruning**: 13,462 chunk-openings of 65,536 (20.5%), 99.7 ms vs 929.3 ms brute
  (9.3x).
- **0 bound violations** over the 4,096 pages and 65,536 chunks.
- **The planted law is not the winner**: at noise 0.25 the true law (id 123456)
  ranks 6,663 of 1,048,576 with `R=0.97196`, while another law reaches
  `R=0.97197`. This reproduces the original's honest finding: with enough noise
  a different law correlates marginally better than the planted one. It is a
  property of the estimator, not of the index.

## Honest limits

- The bounds are exact FP32 real arithmetic (the XPv4 algebra, not the int8
  quantized production kernel of the original).
- `DP`/`DC` are heuristic pruning margins; the stop rule is exact given a valid
  bound.
- The genome is synthetic (four analytic families, page-clustered). It is not a
  claim about real symbolic regression or a physics discovery.
- The build is slow (~14 s) because it evaluates exp/cos over 1M x 128 probes;
  the search is what is measured.

## Build and run

Linux or WSL (POSIX):

```bash
gcc -O3 -march=native xp_symreg_d128.c -o xp_symreg_d128 -lm
./xp_symreg_d128               # NOISE=0.25
NOISE=0.1 ./xp_symreg_d128
SEED=42 NOISE=0.1 ./xp_symreg_d128
```

or `./run.sh` / `make run`.

## License

MIT.
