# Interval ECDLP solver on secp256k1 (Pollard's Kangaroo)

A from-scratch implementation of **Pollard's Kangaroo** method for the
*interval* elliptic-curve discrete-log problem on **secp256k1**: given a public
key `Q = k·G` where the private scalar `k` is known to lie in a bounded range
`[a, b]`, recover `k`.

This is the exact technique used against the exposed-public-key
[Bitcoin puzzle](https://privatekeys.pw/puzzles/bitcoin-puzzle-tx) addresses
(#135, #140, …), where the puzzle's design narrows the key to a known interval.

## How it works (for non-cryptographers)

A Bitcoin wallet is a pair of numbers: a **private key** (a huge secret number)
and a **public key** (a point anyone can see). You make the public key from the
private one with special curve math, and it's a **one-way street** — easy
forwards, meant to be impossible backwards. If it *weren't* one-way, knowing a
public key would let you spend that wallet.

Picture every possible secret as a spot on a very long number line. Normally the
secret could be *anywhere*, so going backwards is hopeless. But some keys are
known to sit inside a small **fenced-off stretch** of that line — and that fence
is the opening this tool exploits:

- A **tame kangaroo** starts at a spot you know and hops along the line. Each
  hop's size depends only on where it's standing, and now and then it plants a
  flag noting how far it has travelled.
- A **wild kangaroo** starts at the *secret* spot — you can place it there using
  the public key, without knowing the number underneath — and hops by the same
  rule.
- Same rule means: the instant the wild one lands where the tame one has been,
  it drops into the tame's footprints forever and runs onto a flag. Subtract the
  two travel distances and the secret number falls out.

The payoff: the kangaroos meet after about the **square root** of the fence
width, instead of checking every spot inside it. That shortcut is the whole
point. It only works while the fence is *small* — real wallets have no fence at
all, which is exactly why this can't touch them (see
[Honest limits](#honest-limits)).

Two implementations are included:

| File | Role | Field arithmetic | Throughput* |
|---|---|---|---|
| `kangaroo.py` | readable reference | `gmpy2` bignum | ~0.21 M steps/s |
| `kangaroo.c`  | fast solver | hand-rolled 4×64-bit, no deps | ~3.8 M steps/s |

\*single core, 2-core cloud VM, no GPU.

---

## The problem

For a random-range ECDLP the only option is a full scan of the interval:
`W = b − a` operations. Pollard's Kangaroo instead solves it in **~2·√W**
group operations — a square-root speedup that is the entire reason the
exposed-pubkey puzzles are even discussed as "attackable."

Concretely: a 48-bit interval is ~2.8×10¹⁴ keys to scan linearly, but only
~3×10⁷ kangaroo steps. This solver recovers a planted 48-bit key in ~40s.

## The algorithm

Two "kangaroos" hop through the group, each hop's size determined only by the
current point's x-coordinate, so any two kangaroos that ever land on the same
point follow identical trajectories forever:

- **Tame** kangaroos start at known scalar positions and record their absolute
  distance.
- **Wild** kangaroos start at the target `Q` plus a known offset and record only
  that offset.

When a tame and a wild land on the same point, `tame_dist = k + wild_dist`, so
`k = tame_dist − wild_dist`. Collisions are detected cheaply via
**distinguished points** (points whose x-coordinate has `d` trailing zero
bits), which are the only ones stored in the hash table.

## What makes the C version fast

1. **Self-contained secp256k1 field.** 256-bit elements as 4×`uint64` limbs,
   `__int128` for products, and the fast reduction the prime
   `p = 2²⁵⁶ − 2³² − 977` allows: a 512-bit product folds back with a single
   multiply by `0x1000003D1` (since `2²⁵⁶ ≡ 0x1000003D1 mod p`). No GMP, no
   libsecp256k1. Validated against `gmpy2`-generated test vectors on startup.

2. **Batched modular inversion (Montgomery's trick).** A point addition needs
   one modular inverse, which dominates cost. Instead of one inversion per
   kangaroo per step, the whole herd of *K* kangaroos is advanced with **one**
   inversion per step: `K` inversions become `1` inversion + `3(K−1)`
   multiplications. This is the single biggest lever and is why the solver runs
   a herd rather than a single pair.

3. **Spread herd (van Oorschot–Wiener).** The tame kangaroos are seeded
   *across the whole interval* rather than clustered at its midpoint, so every
   wild kangaroo always has a nearby tame trail to collide with and the
   parallelism actually shortens wall-clock time. (See the write-up of the bug
   below — getting this wrong silently breaks large herds.)

## A bug worth keeping in the README

My first herd version clustered all tame kangaroos at the interval midpoint.
It worked for 2–8 kangaroos and silently failed for 64+: the solver burned
hundreds of millions of steps and found nothing. Both herds were emitting
distinguished points at equal rates, but **zero** cross-collisions.

The cause was not the crypto — it was the geometry. A wild kangaroo has to
*drift* up to half the interval (≈√W jumps) before it reaches a clustered tame
trail. With a large herd, each kangaroo gets proportionally fewer jumps in the
same budget, so none drifted far enough. Spreading the tame herd across the
interval fixed it, and the step count then correctly *drops* as the herd grows.
Lesson: in parallel kangaroo, herd **placement** is as load-bearing as the
jump function.

## Validation & throughput

```
$ ./kangaroo --selftest
selftest: ALL VECTORS PASS

$ ./kangaroo 40 1024
40-bit  k = 0x...  VERIFIED  steps=4419584  herd=1024  2.15s  2.05 Msteps/s
$ ./kangaroo 44 1024
44-bit  k = 0x...  VERIFIED  steps=10822656 herd=1024  2.82s  3.84 Msteps/s
$ ./kangaroo 48 1024
48-bit  k = 0x...  VERIFIED  steps=152476672 herd=1024 41.78s 3.65 Msteps/s
```

Each run plants a random key in `[2^(bits-1), 2^bits)`, recovers it from the
public key alone, and cryptographically verifies `k·G == Q`.

## Honest limits

This is a correct, fast *reference* — not a record-setter, and it cannot touch
a live Bitcoin puzzle. Every unsolved puzzle is ≥71 bits, i.e. √W ≥ 2³⁵ for the
pubkey-exposed ones (2⁶⁷+ for #135-class). Extrapolating this solver's rate:

| Target | Method | ~ops | This box | 1 GPU | Large pool |
|---|---|---|---|---|---|
| #71 (pubkey hidden) | brute scan | 2⁷⁰ | ~10⁸ yr | ~10⁴ yr | centuries |
| #135 (pubkey shown) | kangaroo | 2⁶⁸ | ~10⁷ yr | ~10³ yr | ~10² yr |

Real solves (e.g. puzzle #135, July 2026) take large distributed GPU farms.
The honest path from here is a dedicated field (5×52-bit limbs, Montgomery or
delayed reduction), the secp256k1 endomorphism (√2 speedup), and a CUDA/Metal
port — then contributing range to a pool, not solo-hunting.

## Build & run

```
gcc -O3 -march=native -pthread -o kangaroo kangaroo.c
./kangaroo --selftest                       # verify field arithmetic vs known vectors
./kangaroo <bits> [herd] [threads] [seed]   # plant a random key and recover it
python3 kangaroo.py                          # readable reference implementation
```

No dependencies for the C version; the Python reference uses `gmpy2`.

### Running against a real public key

`--pubkey` takes an actual point `Q = (Qx, Qy)` and an interval `[a, b]` and
recovers the private scalar — nothing planted:

```
./kangaroo --pubkey <Qx_hex> <Qy_hex> <a_hex> <b_hex> [herd] [threads]
```

Example (recovering a 44-bit key given only its public key and range):

```
$ ./kangaroo --pubkey c6e8ab36...d2b0 a7915730...0ec5 80000000000 fffffffffff 1024 2
[pubkey mode] interval width ~2^43, herd=1024, threads=2
recovered k = 0xe17676b1b69
verify k*G==Q: YES   4.20s  3.09 Msteps/s
```

Point it at a *solved* puzzle's public key (keys are public) to watch it
reproduce a known answer, or at any key-recovery CTF target whose range you
know. The honest-limits table above still applies: keep the interval small
enough that √W is reachable.

Input is validated: an off-curve `(Qx, Qy)` or an inverted range is rejected
with a clear message instead of running forever, and the distinguished-point
table bails out (rather than spinning) if it ever overloads.

### Reproduce the Puzzle #50 solve

Puzzle #50's private key is public (`0x22bd43c2e9354`), so you can hand the tool
only its **public key** and its range and watch it rederive the key from scratch:

```
./kangaroo --pubkey \
  f46f41027bbf44fafd6b059091b900dad41e6845b2241dc3254c7cdd3c5a16c6 \
  eb3dfcc04c320b55c529291478550be6072977c0c86603fb2e4f5283631064fb \
  2000000000000 3ffffffffffff 2048 2

[pubkey mode] interval width ~2^49, herd=2048, threads=2
recovered k = 0x22bd43c2e9354
verify k*G==Q: YES   ~20s  (2-core cloud VM; faster with more cores)
```

Runtime varies with the random walk and your core count — expect roughly
15–40s on 2 cores. It's a genuine rederivation from public data, not a lookup.

### Threads

The herd is split across cores with pthreads (shared distinguished-point
table under a mutex). On the 2-core test box, throughput rose from ~2.3 to
~3.0 M steps/s; on a many-core machine the scaling is close to linear until
the DP table lock contends.
