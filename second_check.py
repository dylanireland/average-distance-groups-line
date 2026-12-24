#!/usr/bin/env python3
"""Second check for the paper "Optimal coalitions in average-distance hedonic games on the line are intervals".

It shares no code with verify.py and uses other methods and larger cases:

  A  two groups, up to 13 agents: all divisions, one agent changes sides at a time,
  B  the inequalities of Section 4 for all group sizes up to 24,
  C  more groups: least costs over all subsets of agents, against intervals that keep equal values together,
  D  the variant of Section 7 in which the average includes the agent itself, with the same cuts and weights,
  E  powers of the distances with an exponent below 1: the family of examples of Section 7,
  F  the open questions of Section 7: exponents above 1 and trees, a small random sample.

Whole numbers and fractions are used everywhere, except in E and for the exponent 1.5 in F, where there is a safe
margin. Python 3.8 or later, no other packages. The last line has to be CONFIRMED.
"""
import random
from fractions import Fraction as Q
from functools import lru_cache
from itertools import groupby


def stop(text):
    raise SystemExit("ERROR: " + text)


def scan(table):
    """`table` is the matrix of the distances. Goes through all divisions into at most two groups and yields the first group
    (as a bit mask, agent 0 is in it), its size and the sums of the distances over the pairs inside the two groups."""
    n = len(table)
    everybody = [sum(row) for row in table]
    near = everybody[:]  # near[i] = sum of the distances from i to the first group, at the beginning everybody
    here = [True] * n
    size, first, second, mask = n, sum(everybody) / 2, 0, (1 << n) - 1
    if all(isinstance(e, int) for e in everybody):
        first = sum(everybody) // 2
    yield mask, size, first, second
    for step in range(1, 1 << n - 1):
        i = (step & -step).bit_length()
        if here[i]:
            first, second, size, sign = first - near[i], second + everybody[i] - near[i], size - 1, -1
        else:
            first, second, size, sign = first + near[i], second - everybody[i] + near[i], size + 1, 1
        here[i] = not here[i]
        near = [u + sign * w for u, w in zip(near, table[i])]
        mask ^= 1 << i
        yield mask, size, first, second


UNIT = 27720  # divisible by 1, ..., 12


def least_cost(table, alone_allowed, whole=False, margin=0):
    """Least cost (times UNIT) and the divisions that have it. With `whole` the average is over the whole group."""
    n = len(table)
    best, winners = None, []
    for mask, m, first, second in scan(table):
        r = n - m
        if not alone_allowed and (m == 1 or r == 1):
            continue
        less = 0 if whole else 1
        c = (first * (2 * UNIT // (m - less)) if m > 1 else 0) + (second * (2 * UNIT // (r - less)) if r > 1 else 0)
        if best is None or c < best - margin:
            best, winners = c, []
        if c <= best + margin:
            winners.append(mask)
    return best, winners


# ------------------------------------------------------------------------------------------------ A

def random_row(number, n):
    kind = number % 4
    if kind == 0:
        v = random.sample(range(3000), n)
    elif kind == 1:  # clusters
        v = [random.choice((0, 0, 500, 700)) + random.randint(0, 30) for _ in range(n)]
    elif kind == 2:  # many equal values
        v = [random.randint(0, 4) for _ in range(n)]
    else:  # a block in the middle and a few values far away on both sides
        v = [random.randint(-3, 3) for _ in range(n - 3)] + [random.randint(-90, -5), random.randint(5, 90), random.randint(5, 90)]
    return sorted(v)


def part_a(instances):
    random.seed(1958)
    for number in range(instances):
        n = random.randint(4, 13)
        v = random_row(number, n)
        table = [[abs(p - q) for q in v] for p in v]
        for alone_allowed in (True, False):
            best, winners = least_cost(table, alone_allowed)
            if not any(mask & mask + 1 == 0 for mask in winners):
                stop("no best division of %r is a cut" % v)
            for mask in winners:
                one = [v[i] for i in range(n) if mask >> i & 1]
                two = [v[i] for i in range(n) if not mask >> i & 1]
                apart = not two or one[-1] <= two[0] or two[-1] <= one[0]
                if not apart and (alone_allowed or len(set(v)) == n):
                    stop("a best division of %r is not sorted: %r and %r" % (v, one, two))
    print("A: %d rows of 4 to 13 values, all divisions into at most two groups" % instances, flush=True)


# ------------------------------------------------------------------------------------------------ B

def kappa(m, a):
    return Q(a * (m - a), m - 1) if m > 1 else Q(0)


def part_b(largest):
    cases = 0
    for m in range(1, largest + 1):
        for r in range(1, largest + 1):
            n = m + r

            def saving(a, b):
                return kappa(n, a + b) - kappa(m, a) - kappa(r, b)
            for a in range(m + 1):
                for b in range(r + 1):
                    x, y, i = Q(a, m), Q(b, r), a + b
                    s = saving(a, b)
                    if s > Q(m * r, n - 1) * (x - y) ** 2:
                        stop("Lemma on two groups, %r" % ((m, r, a, b),))
                    if x < y:
                        continue
                    if a < m and b > 0:
                        t = saving(a + 1, b - 1)
                        if t < s or (a > 0 and t == s):
                            stop("Step 1, %r" % ((m, r, a, b),))
                    if a < m and i >= 2 and saving(a + 1, b) * (i - 1) < s * (i + 1):
                        stop("Step 2, %r" % ((m, r, a, b),))
                    if x > y and s > (x - y) * kappa(n, i):
                        stop("Step 3, %r" % ((m, r, a, b),))
                    cases += 1
    for n in range(2, 2 * largest + 1):
        for c in range(1, n):
            for i in range(1, n):
                h = kappa(n, i) - kappa(c, min(i, c)) - kappa(n - c, max(i - c, 0))
                if i == c:
                    good = h == Q(c * (n - c), n - 1)
                elif i < c:
                    good = h == Q(i * (i - 1) * (n - c), (c - 1) * (n - 1))
                else:
                    good = h == Q((n - i) * (n - i - 1) * c, (n - c - 1) * (n - 1))
                if not good or h < 0 or (2 <= i <= n - 2 and h == 0):
                    stop("saving of a cut, %r" % ((n, c, i),))
    print("B: the inequalities of Section 4 in %d cases" % cases, flush=True)


# ------------------------------------------------------------------------------------------------ C

def part_c(instances):
    random.seed(2002)
    for number in range(instances):
        n = random.randint(5, 9)
        top = (3, 6, 60, 2000)[number % 4]
        v = sorted(random.randint(0, top) for _ in range(n))
        for alone in (0, None):

            def price(own):
                m = len(own)
                if m == 1:
                    return alone
                return Q(2 * sum(own[q] - own[p] for q in range(m) for p in range(q)), m - 1)
            subset_price = {}
            for s in range(1, 1 << n):
                subset_price[s] = price([v[i] for i in range(n) if s >> i & 1])

            @lru_cache(maxsize=None)
            def least(s, k):  # least cost of a division of the set s into at most k groups, None if there is none
                if s == 0:
                    return 0
                if k == 0:
                    return None
                low = s & -s
                rest, t, best = s ^ low, s ^ low, None
                while True:  # t runs through the subsets of rest, low | t is the group of the smallest agent
                    p = subset_price[low | t]
                    if p is not None and (best is None or p < best):
                        q = least(rest ^ t, k - 1)
                        if q is not None and (best is None or p + q < best):
                            best = p + q
                    if t == 0:
                        return best
                    t = t - 1 & rest
            borders = [i for i in range(n + 1) if i in (0, n) or v[i - 1] != v[i]]

            @lru_cache(maxsize=None)
            def tail(place, k):  # the same for the agents from borders[place] on, groups begin and end at borders
                if place == len(borders) - 1:
                    return 0
                if k == 0:
                    return None
                best = None
                for end in range(place + 1, len(borders)):
                    p, q = price(v[borders[place]:borders[end]]), tail(end, k - 1)
                    if p is not None and q is not None and (best is None or p + q < best):
                        best = p + q
                return best
            for k in range(1, n + 1):
                if least((1 << n) - 1, k) != tail(0, k):
                    stop("%r into at most %d groups: %s over all divisions, %s over sorted ones"
                         % (v, k, least((1 << n) - 1, k), tail(0, k)))
    print("C: %d rows of 5 to 9 values, every number of groups, both variants" % instances, flush=True)


# ------------------------------------------------------------------------------------------------ D

def part_d(largest):
    """The cost of a group is the sum of |v - v'| over all ordered pairs, divided by m. At a gap with a members to its left
    this is 2a(m - a)/m."""
    count = 0
    for n in range(2, largest + 1):
        def gap(m, a):
            return Q(a * (m - a), m) if m else Q(0)
        cut = {c: [gap(n, i) - gap(c, min(i, c)) - gap(n - c, max(i - c, 0)) for i in range(n + 1)] for c in range(1, n)}
        for code in range(1, 1 << n - 1):
            second = [0] + [code >> i & 1 for i in range(n - 1)]  # agent 1 is in the first group
            r = sum(second)
            m = n - r
            b = [sum(second[:i]) for i in range(n + 1)]
            a = [i - b[i] for i in range(n + 1)]
            tilt = [a[i] * r - b[i] * m for i in range(n + 1)]
            weights = {}
            for sign, block in groupby(range(1, n), key=lambda i: (tilt[i] > 0) - (tilt[i] < 0)):
                block = list(block)
                p, q = block[0], block[-1]
                if sign > 0:
                    c, w = a[q] + b[p], a[q] * r - b[p] * m
                elif sign < 0:
                    c, w = b[q] + a[p], b[q] * m - a[p] * r
                else:
                    continue
                weights[c] = weights.get(c, 0) + w
            if sum(weights.values()) != m * r:
                stop("weights do not add up to 1, %r" % second)
            strict = False
            for i in range(1, n):
                mine = gap(n, i) - gap(m, a[i]) - gap(r, b[i])
                mix = sum(w * cut[c][i] for c, w in weights.items()) / (m * r)
                if mix < mine:
                    stop("average over the whole group, %r, place %d" % (second, i))
                strict = strict or mix > mine
            if strict == (second == sorted(second)):
                stop("equality at all places should occur exactly for cuts, %r" % second)
            count += 1
    random.seed(1712)
    for number in range(40):
        v = random_row(number, random.randint(4, 11))
        best, winners = least_cost([[abs(p - q) for q in v] for p in v], True, whole=True)
        for mask in winners:
            one, two = [u for i, u in enumerate(v) if mask >> i & 1], [u for i, u in enumerate(v) if not mask >> i & 1]
            if two and one[-1] > two[0] and two[-1] > one[0]:
                stop("average over the whole group, %r: %r and %r" % (v, one, two))
    print("D: average over the whole group, %d divisions of up to %d agents, 40 rows of values" % (count, largest), flush=True)


# ------------------------------------------------------------------------------------------------ E

def part_e():
    """r agents with the value 0, t with 1, r with 2. Everybody pays the average of the s-th powers of the distances."""
    for s, r, t in ((0.5, 3, 12), (0.8, 5, 150), (0.9, 10, 600)):
        far = 2 ** s

        def cost(x, y, z):
            m = x + y + z
            return 2 * (x * y + y * z + x * z * far) / (m - 1) if m > 1 else 0.0
        target = cost(r, 0, r) + cost(0, t, 0)
        for x in range(r + 1):
            for y in range(t + 1):
                for z in range(r + 1):
                    if (x, y, z) in ((r, 0, r), (0, t, 0)):
                        continue
                    if cost(x, y, z) + cost(r - x, t - y, r - z) < target + 1e-6:
                        stop("exponent %.1f: another division is as good, %r" % (s, (x, y, z)))
    print("E: exponents 0.5, 0.8 and 0.9, the best division takes the two outer values together", flush=True)


# ------------------------------------------------------------------------------------------------ F

def part_f():
    random.seed(77)
    for number in range(60):
        v = random_row(number, random.randint(4, 10))
        for s in (1.5, 2, 3):
            table = [[abs(p - q) ** s for q in v] for p in v]
            for alone_allowed in (True, False):
                best, winners = least_cost(table, alone_allowed, margin=1e-3 if s == 1.5 else 0)
                if not any(mask & mask + 1 == 0 for mask in winners):
                    stop("exponent %s: no best division of %r is a cut" % (s, v))

    def tree(parents, lengths, places):
        """Distances of the nodes, and of the agents at the given nodes."""
        nodes = len(parents)
        way = []
        for u in range(nodes):
            steps, length = {}, 0
            while u is not None:
                steps[u] = length
                length += lengths[u]
                u = parents[u]
            way.append(steps)
        d = [[min(way[a][u] + way[b][u] for u in way[a] if u in way[b]) for b in range(nodes)] for a in range(nodes)]
        return d, [[d[a][b] for b in places] for a in places]

    def common_nodes(d, places, mask):
        def spanned(own):
            return {u for u in range(len(d)) if any(d[a][u] + d[u][b] == d[a][b] for a in own for b in own)}
        one = {p for i, p in enumerate(places) if mask >> i & 1}
        two = {p for i, p in enumerate(places) if not mask >> i & 1}
        return len(spanned(one) & spanned(two))
    for number in range(150):
        nodes = random.randint(4, 8)
        parents = [None] + [random.randrange(i) for i in range(1, nodes)]
        lengths = [0] + [random.randint(1, random.choice((3, 20))) for _ in range(1, nodes)]
        places = [random.randrange(nodes) for _ in range(random.randint(4, 10))]
        d, table = tree(parents, lengths, places)
        for alone_allowed in (True, False):
            best, winners = least_cost(table, alone_allowed)
            if not any(common_nodes(d, places, mask) <= 1 for mask in winners):
                stop("tree %r %r with agents at %r" % (parents, lengths, places))
    # a tree for which the statement is false if the average is over the whole group
    places = [0, 1, 1, 2, 2, 2, 2, 3, 5, 6, 7, 8]
    d, table = tree([None, 0, 0, 2, 1, 4, 5, 2, 4, 0], [0, 1, 1, 2, 3, 1, 14, 7, 17, 15], places)
    best, winners = least_cost(table, True, whole=True)
    if Q(best, UNIT) != Q(322, 5) or any(common_nodes(d, places, mask) <= 1 for mask in winners):
        stop("example of a tree with the average over the whole group")
    print("F: exponents 1.5, 2 and 3 for 60 rows of values, 150 trees and one example of a tree", flush=True)


if __name__ == "__main__":
    part_a(160)
    part_b(24)
    part_c(24)
    part_d(12)
    part_e()
    part_f()
    print("CONFIRMED")
