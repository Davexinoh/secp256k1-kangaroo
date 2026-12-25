"""
Pollard's Kangaroo (lambda) for the interval ECDLP on secp256k1.
Given Q = k*G with k known to lie in [a, b], recover k.
This is the exact technique used against the exposed-pubkey Bitcoin puzzles
(#135, #140, ...). Here we PLANT a key in a bounded interval and recover it,
to prove the solver on the real curve.
"""
import gmpy2, random, time
from gmpy2 import mpz

# secp256k1
P  = mpz(0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F)
N  = mpz(0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141)
Gx = mpz(0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798)
Gy = mpz(0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8)

def inv(x): return gmpy2.invert(x, P)

def padd(Pt, Qt):
    if Pt is None: return Qt
    if Qt is None: return Pt
    x1,y1 = Pt; x2,y2 = Qt
    if x1 == x2:
        if (y1 + y2) % P == 0: return None
        m = (3*x1*x1) * inv(2*y1) % P          # double
    else:
        m = (y2 - y1) * inv(x2 - x1) % P
    x3 = (m*m - x1 - x2) % P
    y3 = (m*(x1 - x3) - y1) % P
    return (x3, y3)

def pmul(k, Pt):
    k = mpz(k) % N
    R = None; A = Pt
    while k > 0:
        if k & 1: R = padd(R, A)
        A = padd(A, A); k >>= 1
    return R

G = (Gx, Gy)

def kangaroo(Q, a, b, dp_bits=None, jump_bits=None, max_steps=None):
    w = b - a
    sq = int(gmpy2.isqrt(w))
    # jump table: powers of two, mean jump ~ 0.5*sqrt(w)
    if jump_bits is None:
        jump_bits = max(2, sq.bit_length() + 2)      # mean jump ~ 0.5*sqrt(w)
    jumps = [1 << i for i in range(jump_bits)]
    jpts  = [pmul(s, G) for s in jumps]              # precomputed s*G
    mean  = sum(jumps)//len(jumps)
    if dp_bits is None:
        # pick DP rate so we expect a healthy number of distinguished points
        dp_bits = max(1, (sq.bit_length() // 2))
    dp_mask = (1 << dp_bits) - 1
    if max_steps is None:
        max_steps = 8 * sq + 1000

    def f(pt): return int(pt[0] % len(jumps))        # jump index from x-coord

    # Tame kangaroo starts at b (scalar b, point b*G), walks forward.
    tame_pos = mpz(b)
    T = pmul(b, G)
    tame = {}      # distinguished x -> accumulated scalar position
    steps = 0
    # Wild kangaroo starts at Q (unknown scalar x in [a,b]), tracks distance only.
    wild_dist = mpz(0)
    W = Q
    t0 = time.time()
    while steps < max_steps:
        steps += 1
        # advance tame
        i = f(T); T = padd(T, jpts[i]); tame_pos += jumps[i]
        if (T[0] & dp_mask) == 0:
            tame[T[0]] = tame_pos
        # advance wild
        j = f(W); W = padd(W, jpts[j]); wild_dist += jumps[j]
        if (W[0] & dp_mask) == 0:
            if W[0] in tame:
                k = (tame[W[0]] - wild_dist) % N
                return int(k), steps, time.time()-t0
    return None, steps, time.time()-t0

if __name__ == "__main__":
    for bits in (24, 32, 40, 44):
        a = 1 << (bits-1)
        b = (1 << bits) - 1
        k_true = mpz(random.randint(int(a), int(b)))
        Q = pmul(k_true, G)
        k_found, steps, dt = kangaroo(Q, a, b)
        ok = (k_found == int(k_true))
        print(f"{bits}-bit  interval [2^{bits-1},2^{bits})  "
              f"true={int(k_true)}  found={k_found}  "
              f"{'OK' if ok else 'FAIL'}  steps={steps}  {dt:.2f}s")
