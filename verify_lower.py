#!/usr/bin/env python3
"""Finite checks for the lower bound. Python 3.8 or newer, standard library only.

The grid and balance tests use integer or rational arithmetic.
Logarithms in the scale and entropy checks use floating point.
"""

from collections import deque
from fractions import Fraction as F
from itertools import product
from math import log


def require(cond):
    if not cond:
        raise AssertionError("failed finite identity")


def neighbours(z):
    x, y = z
    return ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1))


def bath(s, z):
    # exp(2 beta)=3.  beta>beta_c since 3>1+sqrt(2).
    return 1 / (1 + F(3) ** (-sum(s[v] for v in neighbours(z))))


def constants():
    # log bounds and arithmetic in the induction, not estimates of beta-dependent L0
    epsprod = F(1)
    prod = F(1)
    for j in range(1, 201):
        a = (2**20) * 4 ** (j - 1)
        b = (2**18) * (j + 1) ** 4
        delta = F(1, 64 * (j + 1) ** 2)
        eps = F(1, (j + 1) ** 2)
        epsprod *= 1 - eps
        prod *= 1 - 4 * delta
        require(epsprod == F(j + 2, 2 * j + 2))
        require(prod > F(1, 2))
        require(a * delta >= 4096 and delta * b >= 16384 and delta * b * b >= 1)
        require(a * delta * b / 400 - 4 * a > 100 * (j + 1) ** 2)
        if j > 1:
            require(F(a, 2 * j * j) > 2 * log(b))
        require(2 * log(b) + log(8) < 100 * (j + 1) ** 2)
        # worst clipped score after a flip if delta fraction of the children disagree
        require((1 - 2 * delta - F(2, b * b)) / (1 - 4 * delta) >= 1)
    print(
        "Scale inequalities checked through j=200. Partial Lipschitz product %.10f"
        % float(1 / prod)
    )


def crossings():
    # Vertex-splitting flow vs a minimum-cost eight-neighbor barrier.
    # The costs are one at good sites, zero at bad sites.
    def flow(good, n):
        cap = {}
        adj = {}

        def add(i, j, c):
            cap[i, j] = c
            cap[j, i] = 0
            adj.setdefault(i, set()).add(j)
            adj.setdefault(j, set()).add(i)

        src, snk = -1, -2
        for x, y in good:
            i = 2 * (x + n * y)
            add(i, i + 1, 1)
            if x == 0:
                add(src, i, n + 1)
            if x == n - 1:
                add(i + 1, snk, n + 1)
            for xx, yy in neighbours((x, y)):
                if (xx, yy) in good:
                    add(i + 1, 2 * (xx + n * yy), n + 1)
        ans = 0
        while True:
            parents = {src: None}
            queue = deque([src])
            while queue and snk not in parents:
                i = queue.popleft()
                for j in adj.get(i, ()):
                    if cap[i, j] and j not in parents:
                        parents[j] = i
                        queue.append(j)
            if snk not in parents:
                return ans
            j = snk
            while j != src:
                i = parents[j]
                cap[i, j] -= 1
                cap[j, i] += 1
                j = i
            ans += 1

    def barrier(good, n):
        dist = {(x, 0): int((x, 0) in good) for x in range(n)}
        q = deque(dist)
        while q:
            x, y = q.popleft()
            for i, j in product((-1, 0, 1), repeat=2):
                z = (x + i, y + j)
                if 0 <= z[0] < n and 0 <= z[1] < n:
                    c = dist[x, y] + (z in good)
                    if c < dist.get(z, n + 1):
                        dist[z] = c
                        q.append(z)
        return min(dist.get((x, n - 1), n + 1) for x in range(n))

    for n in (2, 3, 4):
        sites = list(product(range(n), repeat=2))
        for mask in range(1 << (n * n)):
            good = {z for i, z in enumerate(sites) if mask >> i & 1}
            require(flow(good, n) == barrier(good, n))
        print("Grid cut equality, %dx%d, %d masks" % (n, n, 1 << (n * n)))


def entropy():
    # Exact rational detailed balance, gradient, and squared speed.
    # exp(2 beta)=3.  The final log comparison uses floating point.
    for n in (2, 3):
        sites = list(product(range(n), repeat=2))
        edge = {z: [v for v in neighbours(z) if v in sites] for z in sites}
        ex = {z: 4 - len(edge[z]) for z in sites}
        outside = {v for z in sites for v in neighbours(z)} - set(sites)

        def sample(x):
            return {
                **{v: 1 for v in outside},
                **{v: 2 * ((x >> i) & 1) - 1 for i, v in enumerate(sites)},
            }

        states = range(1 << len(sites))
        s = list(map(sample, states))

        def weights(sign):
            w = []
            for a in s:
                count = sum(a[z] != a[v] for z in sites for v in edge[z]) // 2
                count += sum(ex[z] for z in sites if a[z] != sign)
                w.append(F(3) ** (-count))
            Z = sum(w)
            return [m / Z for m in w]

        p = weights(1)
        m = weights(-1)
        h = [a / b for a, b in zip(m, p)]
        require(max(h) <= 3 ** (4 * n))
        E = F(0)
        I0 = F(0)
        J = F(0)
        area = [sum(a[z] for z in sites) for a in s]
        direct = F(0)
        for x in states:
            for i, z in enumerate(sites):
                y = x ^ (1 << i)
                rate = bath(s[x], z) if s[x][z] < 0 else 1 - bath(s[x], z)
                q = p[x] * rate
                require(q == p[y] * (1 - rate))
                d = area[y] - area[x]
                direct += m[x] * rate * d
                E += q * (h[x] - h[y]) * d / 2
                I0 += q * (h[x] - h[y]) ** 2 / (h[x] + h[y])
                J += m[x] * rate * d * d
        require(E == direct and 2 * E * E <= I0 * J)
        require(
            sum(float(v) * log(float(t)) for v, t in zip(m, h))
            <= 4 * n * log(3) + 1e-12
        )
        print(
            "Entropy speed and balance at n=%d, %d directed edges"
            % (n, len(states) * len(sites))
        )


if __name__ == "__main__":
    constants()
    entropy()
    crossings()
    print("PASS. No numerical verification of large-volume bounds is claimed.")
