"""计算输入整数列表的约数和 sigma(X)。

针对 2 <= X <= 2^62 - 1，采用小素数 primorial GCD 预筛、
64 位确定性 Miller-Rabin 素性测试、平方/立方/近素数 Fermat 快速判定、
以及短突发 Pollard-Brent + 多多项式二次筛（MPQS）混合分解策略。
"""

import math
import os


def _sieve_primes(limit):
    # 生成不超过 limit 的所有素数（使用 bytearray 切片筛，启动耗时约 0.02 ms）
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = 0
    sieve[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


_PRIMES = _sieve_primes(1000)
_ODD_PRIMES = tuple(_PRIMES[1:])
_TRIAL_SQ = 1009 * 1009  # 去掉 <= 997 的因子后，小于该值的剩余数必为素数

# 奇素数 primorial（3 * 5 * ... * 997），用于一次 C 级 gcd 快速判断是否存在小因子
_ODD_PRIMORIAL = 1
for _p in _ODD_PRIMES:
    _ODD_PRIMORIAL *= _p


def _is_prime(n):
    # 调用前已保证 n >= _TRIAL_SQ 且无 <= 997 的素因子，故所有检测基均严格小于 n
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        # 2^64 以内确定性 Miller-Rabin 7 基集合（Feitsma-Galway / Sinclair）
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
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


def _is_prime_small(n):
    # 供 MPQS 选择辅助素数 q 使用的通用素性判定（q 通常为数百到数千）
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 1681:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in (2, 7, 61) if n < 4759123141 else (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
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


def _brent(n, max_steps=0):
    # Pollard's rho + Brent 环检测；4 路展开减少 Python 循环开销
    # max_steps > 0 时仅作短突发探测，超时返回 0 交给 MPQS
    gcd = math.gcd
    total_steps = 0
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = 0
        x = 2
        while g == 1:
            x = y
            steps = r
            while steps >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                steps -= 8
            while steps:
                y = (y * y + c) % n
                steps -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 256 if 256 < r - k else r - k
                acc = 1
                for _ in range(lim >> 2):
                    y1 = (y * y + c) % n
                    y2 = (y1 * y1 + c) % n
                    y3 = (y2 * y2 + c) % n
                    y = (y3 * y3 + c) % n
                    acc = (acc * ((x - y1) * (x - y2)) * ((x - y3) * (x - y))) % n
                for _ in range(lim & 3):
                    y = (y * y + c) % n
                    acc = (acc * (x - y)) % n
                g = gcd(acc, n)
                k += 256
                total_steps += lim
                if max_steps and g == 1 and total_steps >= max_steps:
                    return 0
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g < n:
            return g
        c += 1
        if max_steps and total_steps >= max_steps:
            return 0


def _tonelli(n, p):
    # 求模奇素数 p 的二次剩余平方根（假设 (n/p) == 1）
    if (p & 3) == 3:
        return pow(n, (p + 1) >> 2, p)
    q = p - 1
    s = (q & -q).bit_length() - 1
    q >>= s
    z = 2
    while pow(z, (p - 1) >> 1, p) != p - 1:
        z += 1
    c = pow(z, q, p)
    r = pow(n, (q + 1) >> 1, p)
    t = pow(n, q, p)
    m = s
    while t != 1:
        i = 1
        tt = (t * t) % p
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        r = (r * b) % p
        t = (t * b * b) % p
        c = (b * b) % p
        m = i
    return r


# 预计算无平方因子乘数及其惩罚项 (-0.5 * ln(k))
_KS = (
    (1, 0.0),
    (3, -0.5493061443340549),
    (5, -0.8047189562170503),
    (7, -0.9729550745276566),
    (11, -1.1989476363991853),
    (13, -1.2824746787307684),
    (15, -1.3540251005511052),
)
_K_PRIMES = tuple((p, (2.0 * p.bit_length() * 0.6931471805599453) / (p - 1)) for p in _ODD_PRIMES[:11])


def _mpqs(n):
    # 多多项式二次筛（MPQS，单大素数变种，a = q^2，bytearray + bitmask 候选扫描）
    isqrt = math.isqrt
    gcd = math.gcd
    from_bytes = int.from_bytes
    bits = n.bit_length()
    if bits <= 50:
        B, M, sk, sl, lp_mult = 250, 900, 15, 14, 32
    elif bits <= 56:
        B, M, sk, sl, lp_mult = 350, 1400, 20, 15, 48
    else:
        B, M, sk, sl, lp_mult = 600, 2000, 30, 16, 64

    # Knuth-Schroeppel 风格选择使小素数更多为二次剩余的乘数 k
    best_k = 1
    best_score = -1e9
    for k, pen in _KS:
        kn = k * n
        score = pen + (1.3862943611198906 if (kn & 7) == 1 else (0.6931471805599453 if (kn & 3) == 1 else 0.0))
        for p, w in _K_PRIMES:
            if pow(kn % p, (p - 1) >> 1, p) == 1:
                score += w
        if score > best_score:
            best_score = score
            best_k = k
    kn = best_k * n

    fb = [2]
    roots = [kn & 1]
    logs = [1]
    fb_all_prod = 1
    for p in _ODD_PRIMES:
        if p > B:
            break
        r = kn % p
        if r == 0:
            g = gcd(p, n)
            if 1 < g < n:
                return g
            continue
        if pow(r, (p - 1) >> 1, p) == 1:
            fb.append(p)
            fb_all_prod *= p
            roots.append(_tonelli(r, p))
            logs.append(p.bit_length())

    fb_len = len(fb)
    fb_bit = {fb[j]: (1 << (j + 1)) for j in range(1, fb_len)}
    fb_zip = [(1 << (j + 1), fb[j], fb[j] * fb[j]) for j in range(1, fb_len)]

    # 跳过小于 sk 的小素数筛分，减少大量字节累加循环
    sieve_start = 1
    while sieve_start < fb_len and fb[sieve_start] < sk:
        sieve_start += 1
    sieve_items = [(fb[j], roots[j], logs[j]) for j in range(sieve_start, fb_len)]

    sieve_len = 2 * M + 1
    base_bits = (M * isqrt(kn) // 2).bit_length()
    thresh = base_bits - sl
    if thresh < 4:
        thresh = 4
    init_byte = 128 - thresh
    if init_byte < 8:
        init_byte = 8
    init_template = bytes([init_byte]) * sieve_len
    high_bit_mask = from_bytes(b"\x80" * sieve_len, "little")

    target_q = isqrt(isqrt(2 * kn) // M)
    if target_q < 3:
        target_q = 3
    q_cand = target_q | 1

    rel_x = []
    rel_q = []
    basis = {}
    partials = {}
    lp_bound = min(B * lp_mult, B * B)

    def add_rel(x_mod, val_abs, mask):
        idx = len(rel_x)
        rel_x.append(x_mod)
        rel_q.append(val_abs)
        comb = 1 << idx
        v = mask
        while v:
            lsb = v & -v
            hit = basis.get(lsb)
            if hit is not None:
                bv, bc = hit
                v ^= bv
                comb ^= bc
            else:
                basis[lsb] = (v, comb)
                return 0
        # 发现 GF(2) 线性相关，构造平方同余 X^2 ≡ Y^2 (mod n)
        x_acc = 1
        y2 = 1
        c = comb
        while c:
            lsb = c & -c
            i = lsb.bit_length() - 1
            x_acc = (x_acc * rel_x[i]) % n
            y2 *= rel_q[i]
            c ^= lsb
        y_val = isqrt(y2) % n
        g = gcd(x_acc - y_val, n)
        if 1 < g < n:
            return g
        g = gcd(x_acc + y_val, n)
        return g if 1 < g < n else 0

    for _ in range(512):
        while True:
            q_cand += 2
            if (q_cand & 3) == 3 and _is_prime_small(q_cand) and pow(kn % q_cand, (q_cand - 1) >> 1, q_cand) == 1:
                break
        q = q_cand
        if kn % q == 0:
            g = gcd(q, n)
            if 1 < g < n:
                return g
            continue
        g = gcd(q, n)
        if 1 < g < n:
            return g
        q_inv = pow(q, -1, n)
        a = q * q
        r0 = pow(kn % q, (q + 1) >> 2, q)
        b = (r0 + (kn - r0 * r0) * pow(2 * r0, -1, q)) % a
        if b > (a >> 1):
            b = a - b
        c_val = (b * b - kn) // a
        two_b = b << 1

        sieve = bytearray(init_template)
        for p, rt, lp in sieve_items:
            am = q % p
            if am == 0:
                continue
            ai = pow((am * am) % p, -1, p)
            bm = b % p
            s1 = ((rt - bm) * ai + M) % p
            s2 = ((-rt - bm) * ai + M) % p
            for idx in range(s1, sieve_len, p):
                sieve[idx] += lp
            if s2 != s1:
                for idx in range(s2, sieve_len, p):
                    sieve[idx] += lp

        # 通过整块整数按位与 0x80 一次跳过全部非候选槽位
        hits = from_bytes(sieve, "little") & high_bit_mask
        while hits:
            lsb = hits & -hits
            idx = (lsb.bit_length() - 1) >> 3
            hits ^= lsb
            x = idx - M
            val = (a * x + two_b) * x + c_val
            if val == 0:
                continue
            if val < 0:
                v = -val
                mask = 1
            else:
                v = val
                mask = 0
            val_abs = v
            tz = (v & -v).bit_length() - 1
            if tz:
                v >>= tz
                if tz & 1:
                    mask |= 2
            # 先用 C 级 gcd 快速剔除非光滑且超出大素数界限的候选
            u = v
            g = gcd(u, fb_all_prod)
            while g > 1:
                u //= g
                g = gcd(u, g)
            if u > lp_bound:
                continue
            w = v // u
            for bit, p, psq in fb_zip:
                if psq > w:
                    if w > 1:
                        mask |= fb_bit[w]
                    break
                if w % p == 0:
                    odd = 0
                    while True:
                        w //= p
                        odd ^= 1
                        if w % p != 0:
                            break
                    if odd:
                        mask |= bit
                    if w == 1:
                        break
            if u == 1:
                g = add_rel(((a * x + b) * q_inv) % n, val_abs, mask)
                if g:
                    return g
            else:
                x_mod = ((a * x + b) * q_inv) % n
                hit = partials.get(u)
                if hit is not None:
                    px, pmask, pval = hit
                    gu = gcd(u, n)
                    if 1 < gu < n:
                        return gu
                    vinv = pow(u, -1, n)
                    g = add_rel((x_mod * px * vinv) % n, (val_abs * pval) // (u * u), mask ^ pmask)
                    if g:
                        return g
                else:
                    partials[u] = (x_mod, mask, val_abs)
    return 0


def _split(n):
    # 快速 Fermat 探测捕获极接近的双素数乘积
    isqrt = math.isqrt
    r = isqrt(n)
    a = r + 1
    for _ in range(4):
        d2 = a * a - n
        b = isqrt(d2)
        if b * b == d2:
            d = a - b
            if 1 < d < n:
                return d
        a += 1

    bits = n.bit_length()
    if bits <= 43:
        return _brent(n)
    d = _brent(n, 512 if bits <= 50 else 1536)
    if d:
        return d
    d = _mpqs(n)
    if d:
        return d
    return _brent(n)


def sigma(n):
    res = 1
    # 1. 快速剥离因子 2
    tz = (n & -n).bit_length() - 1
    if tz:
        n >>= tz
        res = (1 << (tz + 1)) - 1
    if n == 1:
        return res

    # 2. 用预计算 primorial 一次判断是否存在 <= 997 的奇素因子
    g = math.gcd(n, _ODD_PRIMORIAL)
    if g > 1:
        for p in _ODD_PRIMES:
            if g % p == 0:
                n //= p
                pk = p
                term = 1 + p
                while n % p == 0:
                    n //= p
                    pk *= p
                    term += pk
                res *= term
                g //= p
                if g == 1:
                    break
        if n == 1:
            return res

    # 3. 剩余部分不含 <= 997 的素因子，先判断是否直接为素数
    if n < _TRIAL_SQ:
        return res * (n + 1)

    factors = {}
    stack = [(n, 1)]
    isqrt = math.isqrt
    while stack:
        x, mult = stack.pop()
        if x < _TRIAL_SQ or _is_prime(x):
            factors[x] = factors.get(x, 0) + mult
            continue
        # 精确判定完全平方数（覆盖 p^2、p^4 及 (pq)^2）
        r = isqrt(x)
        if r * r == x:
            stack.append((r, mult << 1))
            continue
        # 精确判定完全立方数（覆盖 p^3）
        if x > 1000000000:
            c = round(x ** (1.0 / 3.0))
            while c * c * c < x:
                c += 1
            while c * c * c > x:
                c -= 1
            if c * c * c == x:
                stack.append((c, mult * 3))
                continue
        d = _split(x)
        stack.append((d, mult))
        stack.append((x // d, mult))

    for p, e in factors.items():
        if e == 1:
            res *= p + 1
        elif e == 2:
            res *= 1 + p * (1 + p)
        else:
            res *= (pow(p, e + 1) - 1) // (p - 1)
    return res


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    in_name = next(name for name in os.listdir(in_dir) if name.endswith(".in"))
    in_path = os.path.join(in_dir, in_name)
    out_path = os.path.join(out_dir, in_name[:-3] + ".out")

    with open(in_path, "rb") as f:
        data = f.read().split()

    n = int(data[0])
    cache = {}
    out = []
    for raw in data[1 : n + 1]:
        x = int(raw)
        ans = cache.get(x)
        if ans is None:
            ans = str(sigma(x))
            cache[x] = ans
        out.append(ans)

    with open(out_path, "w", encoding="ascii") as f:
        f.write("\n".join(out))
        f.write("\n")


if __name__ == "__main__":
    main()
