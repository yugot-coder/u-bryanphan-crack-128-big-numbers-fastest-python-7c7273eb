import os, sys
from math import gcd, isqrt

def _sieve():
    n = 1000
    s = bytearray(b"\x01") * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if s[i]:
            s[i*i::i] = b"\x00" * len(s[i*i::i])
    return [i for i, v in enumerate(s) if v]
_SMALL = _sieve()
_PRIM = 1
for _p in _SMALL:
    _PRIM *= _p

_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True

def brent_one(n):
    c = 1 + (n % 97)
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = 0
        ys = 0
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1

def batch_rho(moduli):
    """moduli: list of distinct composite ints (no small factor, not prime,
    not a perfect power). Returns dict m -> proper factor of m.
    One Brent walk modulo the product of a group of moduli advances the
    walk modulo every modulus at once (CRT); a gcd against the product
    reveals whichever modulus collided first."""
    result = {}
    # group by total bits so the big-int modulus stays moderate
    groups = []
    cur = []
    bits = 0
    for m in sorted(moduli, reverse=True):
        b = m.bit_length()
        if cur and bits + b > 1536:
            groups.append(cur)
            cur = []
            bits = 0
        cur.append(m)
        bits += b
    if cur:
        groups.append(cur)
    for group in groups:
        active = list(group)
        N = 1
        for m in active:
            N *= m
        c = 1
        y = 2 % N
        r = 1
        q = 1
        x = y
        m_batch = 256
        while active:
            x = y
            for _ in range(r):
                y = (y * y + c) % N
            k = 0
            while k < r and active:
                ys = y
                lim = m_batch if m_batch < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % N
                    q = q * (x - y) % N
                g = gcd(q, N)
                k += m_batch
                if g > 1:
                    remaining = []
                    for mod in active:
                        d = gcd(g, mod)
                        if d == 1:
                            remaining.append(mod)
                        elif d < mod:
                            result[mod] = d
                        else:
                            # both factors collided inside this batch:
                            # replay the batch modulo mod alone
                            yy = ys % mod
                            xx = x % mod
                            found = None
                            for _ in range(lim):
                                yy = (yy * yy + c) % mod
                                dd = gcd(xx - yy, mod)
                                if 1 < dd < mod:
                                    found = dd
                                    break
                            result[mod] = found if found else brent_one(mod)
                    active = remaining
                    if not active:
                        break
                    N = 1
                    for mod in active:
                        N *= mod
                    x %= N
                    y %= N
                    q = 1
            r <<= 1
            if r > (1 << 24) and active:
                for mod in active:
                    result[mod] = brent_one(mod)
                break
    return result

def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    xs = nums[1:1 + count]
    # outputs[i] = list of prime factors found for xs[i]
    outputs = [[] for _ in xs]
    # work items: (value, owner index); duplicates share via cache at end
    cache = {}
    uniq = []
    seen_x = set()
    for x in xs:
        if x not in seen_x:
            seen_x.add(x)
            uniq.append(x)
    out_of = {x: [] for x in uniq}
    stack = [(x, x) for x in uniq]  # (value to split, original x)
    while stack:
        pending = {}  # modulus -> list of original x waiting on it
        while stack:
            n, owner = stack.pop()
            if n == 1:
                continue
            g = gcd(n, _PRIM)
            if g > 1:
                for p in _SMALL:
                    if p * p > n:
                        break
                    while n % p == 0:
                        out_of[owner].append(p)
                        n //= p
                    if n == 1:
                        break
                if n == 1:
                    continue
            if is_prime(n):
                out_of[owner].append(n)
                continue
            r = isqrt(n)
            if r * r == n:
                stack.append((r, owner))
                stack.append((r, owner))
                continue
            t = round(n ** (1.0 / 3.0))
            cubed = False
            for cand in (t - 1, t, t + 1):
                if cand > 1 and cand * cand * cand == n:
                    stack.append((cand, owner))
                    stack.append((cand, owner))
                    stack.append((cand, owner))
                    cubed = True
                    break
            if cubed:
                continue
            pending.setdefault(n, []).append(owner)
        if pending:
            factors = batch_rho(list(pending.keys()))
            for mod, owners in pending.items():
                d = factors[mod]
                e = mod // d
                for owner in owners:
                    stack.append((d, owner))
                    stack.append((e, owner))
    lines = []
    for x in xs:
        line = cache.get(x)
        if line is None:
            fac = out_of[x]
            fac.sort()
            line = " ".join(map(str, fac))
            cache[x] = line
        lines.append(line)
    return "\n".join(lines) + "\n"

def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as f:
            data = f.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join("/output", out_name), "w") as f:
            f.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))

if __name__ == "__main__":
    main()
