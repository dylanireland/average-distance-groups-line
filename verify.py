#!/usr/bin/env python3
"""Checks for the paper "Optimal coalitions in average-distance hedonic games on the line are intervals".

n agents with values on a line are divided into at most k groups. A member of a group with m >= 2 members pays
the average distance to the other m - 1 members. A lone agent pays 0 (variant HIS) or infinity (variant UIS).
The program tests on small cases, in whole numbers and fractions, without rounding:

  part 1  the theorem, from the definition, by comparing all divisions into groups,
  part 2  the mixture of cuts from the proof, for every division into two groups,
  part 3  the algorithm of the paper,
  part 4  the examples in the text.

Python 3.8 or later, no other packages. The last line has to be CONFIRMED.
"""
import random
from fractions import Fraction
from itertools import product

INFINITE = float("inf")
SCALE = 840  # a multiple of 1, ..., 8: all costs of groups with at most 9 members become whole numbers


def fail(*words):
    raise SystemExit("ERROR: " + " ".join(str(w) for w in words))


# ---------------------------------------------------------------- the definitions

def group_cost(values, lone):
    """Sum of what the members pay, times SCALE. `lone` is what an agent pays that is alone in its group."""
    m = len(values)
    if m == 1:
        return lone
    total = 0
    for i in range(m):
        distances = sum(abs(values[i] - values[j]) for j in range(m) if j != i)
        total += Fraction(distances * SCALE, m - 1)
    return int(total) if total == int(total) else total


def divisions(n):
    """All divisions of the agents 0, ..., n-1 into groups. A group is a number whose binary digits mark its members."""
    if n == 0:
        yield ()
        return
    for d in divisions(n - 1):
        for g in range(len(d)):
            yield d[:g] + (d[g] | 1 << n - 1,) + d[g + 1:]
        yield d + (1 << n - 1,)


def members(group, n):
    return [i for i in range(n) if group >> i & 1]


def is_sorted(division, values):
    """If i and j are in a group, every agent whose value is between v_i and v_j, ends included, is in this group."""
    for group in division:
        own = [values[i] for i in members(group, len(values))]
        if any(min(own) <= v <= max(own) and not group >> l & 1 for l, v in enumerate(values)):
            return False
    return True


def is_weakly_sorted(division, values):
    """The groups can be numbered so that no member of a group has a larger value than a member of a later group."""
    ranges = sorted((min(own), max(own)) for own in ([values[i] for i in members(g, len(values))] for g in division))
    return all(first[1] <= second[0] for first, second in zip(ranges, ranges[1:]))


# ---------------------------------------------------------------- the algorithm of Section 6

def interval_costs(values, lone):
    """C(i, j): cost of the group of the agents i+1, ..., j (numbered from 1), times SCALE, from two rows of partial sums."""
    n = len(values)
    s, t = [0], [0]
    for j, v in enumerate(values, 1):
        s.append(s[-1] + v)
        t.append(t[-1] + j * v)

    def cost(i, j):
        if j - i == 1:
            return lone
        return Fraction(2 * SCALE * (2 * (t[j] - t[i]) - (i + j + 1) * (s[j] - s[i])), j - i - 1)
    return n, cost


def best_costs(values, lone):
    """Least cost of a division into at most k groups for k = 1, ..., n, by dynamic programming over intervals."""
    n, cost = interval_costs(values, lone)
    row = [0] + [cost(0, j) for j in range(1, n + 1)]
    result = [row[n]]
    for _ in range(2, n + 1):
        row = [0] + [min([row[j]] + [row[i] + cost(i, j) for i in range(1, j)]) for j in range(1, n + 1)]
        result.append(row[n])
    return result


def best_costs_fast(values, lone, kmax):
    """The same up to kmax with fewer comparisons: the best last group begins later for larger j."""
    n, cost = interval_costs(values, lone)
    row = [0] + [cost(0, j) for j in range(1, n + 1)]
    result = [row[n]]
    for _ in range(2, kmax + 1):
        new = row[:]

        def solve(lo, hi, first, last):
            if lo > hi:
                return
            j = (lo + hi) // 2
            best, place = INFINITE, first
            for i in range(first, min(last, j - 1) + 1):
                c = row[i] + cost(i, j)
                if c < best:
                    best, place = c, i
            new[j] = min(new[j], best)
            solve(lo, j - 1, first, place)
            solve(j + 1, hi, place, last)
        solve(2, n, 1, n - 1)
        row = new
        result.append(row[n])
    return result


# ---------------------------------------------------------------- part 1 and part 3

def test_instance(values, table):
    """Compares all divisions. Returns the number of optimal divisions that are not weakly sorted (UIS, equal values)."""
    n = len(values)
    different = len(set(values)) == n
    exceptions = 0
    for lone in (0, INFINITE):
        price = [0] + [group_cost([values[i] for i in members(g, n)], lone) for g in range(1, 1 << n)]
        totals = [sum(price[g] for g in d) for d in table]
        best = [INFINITE] * (n + 1)
        for d, c in zip(table, totals):
            best[len(d)] = min(best[len(d)], c)
        for k in range(2, n + 1):
            best[k] = min(best[k], best[k - 1])
        found = [False] * (n + 1)
        for d, c in zip(table, totals):
            if c == INFINITE or c != best[len(d)]:
                continue  # not optimal, for no number of groups
            strictly = is_sorted(d, values)
            for k in range(len(d), n + 1):
                found[k] = found[k] or (strictly and c == best[k])
            if different and not strictly:
                fail("an optimal division is not sorted:", values, d)
            if not is_weakly_sorted(d, values):
                if lone == 0:
                    fail("an optimal division is not weakly sorted:", values, d)
                exceptions += 1
        for k in range(1, n + 1):
            if best[k] < INFINITE and not found[k]:
                fail("no optimal division is sorted:", values, "at most", k, "groups")
        if best_costs(values, lone) != best[1:]:
            fail("the algorithm finds another cost:", values)
    return exceptions


def part_1():
    random.seed(20261224)
    for n, gaps in ((2, 9), (3, 9), (4, 6), (5, 4), (6, 3), (7, 1)):
        table = list(divisions(n))
        count = exceptions = 0
        for steps in product(range(gaps + 1), repeat=n - 1):
            values = [0]
            for s in steps:
                values.append(values[-1] + s)
            exceptions += test_instance(values, table)
            count += 1
        print("n = %d: %5d rows of values (gaps 0 to %d), all %d divisions compared; UIS with equal values: %d exceptions to (c)"
              % (n, count, gaps, len(table), exceptions), flush=True)
    for n, count in ((7, 120), (8, 25)):
        table = list(divisions(n))
        for r in range(count):
            big = (3, 40, 1000)[r % 3]
            test_instance(sorted(random.randint(0, big) for _ in range(n)), table)
        print("n = %d: %5d random rows of values, all %d divisions compared" % (n, count, len(table)), flush=True)


# ---------------------------------------------------------------- part 2

def place_cost(m, a):
    """What the gap costs if a of the m members are to its left: the cost of the group with a values 0 and m - a values 1."""
    if m <= 1:
        return Fraction(0)
    values = [0] * a + [1] * (m - a)
    return sum(Fraction(sum(abs(u - w) for w in values), m - 1) for u in values)


def runs_of(word):
    """The runs of a division, given as a word in A and B: a list of (first place, last place, cut, weight)."""
    n, m = len(word), word.count("A")
    a = [word[:i].count("A") for i in range(n + 1)]
    b = [i - a[i] for i in range(n + 1)]
    x = [Fraction(a[i], m) for i in range(n + 1)]
    y = [Fraction(b[i], n - m) for i in range(n + 1)]
    result, p = [], 1
    while p < n:
        if x[p] == y[p]:
            p += 1
            continue
        q = p
        while q + 1 < n and (x[q + 1] > y[q + 1]) == (x[p] > y[p]) and x[q + 1] != y[q + 1]:
            q += 1
        if x[p] > y[p]:
            result.append((p, q, a[q] + b[p], x[q] - y[p]))
        else:
            result.append((p, q, b[q] + a[p], y[q] - x[p]))
        p = q + 1
    return result


def part_2(nmax):
    cost = [[place_cost(m, a) for a in range(m + 1)] for m in range(nmax + 1)]
    checked = 0
    for n in range(2, nmax + 1):
        # saving of the cut c at the place i, compared with one group
        cut = [None] + [[None] + [cost[n][i] - cost[c][min(i, c)] - cost[n - c][max(0, i - c)] for i in range(1, n)] for c in range(1, n)]
        for number in range((1 << n - 1) - 1):
            word = "A" + "".join("AB"[number >> i & 1 ^ 1] for i in range(n - 1))
            m = word.count("A")
            a = [word[:i].count("A") for i in range(n + 1)]
            saving = [None] + [cost[n][i] - cost[m][a[i]] - cost[n - m][i - a[i]] for i in range(1, n)]
            runs = runs_of(word)
            weight = [Fraction(0)] * n
            for p, q, c, w in runs:
                if not (1 <= c < n and w > 0):
                    fail("cut or weight out of range:", word)
                weight[c] += w
            if sum(weight) != 1:
                fail("the weights do not add up to 1:", word)
            tests = [weight]
            if 2 <= m <= n - 2:  # UIS: the weights of the cuts 1 and n - 1 go to the cut 2
                moved = weight[:]
                moved[1] = moved[n - 1] = Fraction(0)
                moved[2] += weight[1] + weight[n - 1]
                tests.append(moved)
            is_cut = "BA" not in word
            for t in tests:
                if sum(t) != 1 or min(t) < 0 or (t is not weight and (t[1] or t[n - 1])):
                    fail("weights after the change for UIS:", word)
                strict = False
                for i in range(1, n):
                    mixture = sum(t[c] * cut[c][i] for c in range(1, n) if t[c])
                    if mixture < saving[i]:
                        fail("the mixture is worse than the division", word, "at the place", i)
                    strict = strict or mixture > saving[i]
                if n >= 4 and not is_cut and not strict:
                    fail("equality at every place:", word)
            checked += 1
    print("mixture of cuts: all %d divisions of 2 to %d agents into two groups" % (checked, nmax), flush=True)


# ---------------------------------------------------------------- part 3

def part_3():
    random.seed(6)
    tested = 0
    for r in range(12):
        values = sorted(random.randint(0, (4, 30, 1000)[r % 3]) for _ in range(12))
        for lone in (0, INFINITE):
            n, cost = interval_costs(values, lone)
            c = {(i, j): cost(i, j) for i in range(n) for j in range(i + 1, n + 1)}
            for b in range(n):
                for a in range(b + 1):
                    for e in range(b + 1, n + 1):
                        for d in range(e, n + 1):
                            tested += 1
                            if c[a, e] + c[b, d] > c[a, d] + c[b, e]:
                                fail("quadrangle inequality:", values, a, b, e, d)
    for r in range(6):
        values = sorted(random.randint(0, (9, 200, 10 ** 6)[r % 3]) for _ in range(36))
        for lone in (0, INFINITE):
            if best_costs_fast(values, lone, 9) != best_costs(values, lone)[:9]:
                fail("the two algorithms differ:", values)
    print("algorithm: %d cases of the quadrangle inequality, slow and fast version agree for 36 agents" % tested, flush=True)


# ---------------------------------------------------------------- part 4: the examples in the text

class Surd:
    """a + b * sqrt(3) with fractions a and b, compared exactly."""

    def __init__(self, a, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(self, other):
        return Surd(self.a + other.a, self.b + other.b)

    def times(self, q):
        return Surd(self.a * q, self.b * q)

    def __lt__(self, other):
        a, b = self.a - other.a, self.b - other.b  # is a + b * sqrt(3) < 0 ?
        if a <= 0 and b <= 0:
            return a < 0 or b < 0
        if a >= 0 and b >= 0:
            return False
        return a * a > 3 * b * b if a < 0 else a * a < 3 * b * b


def plane_example(corners, center, step, lone_allowed):
    """Corners of a regular polygon with radius 1 and points at its center. `step` lists the distances of the corners. The best
    division must be corners against center. Returns its cost and the least cost of the others."""
    n = corners + center

    def distance(i, j):
        if i >= corners and j >= corners:
            return Surd(0)
        if i >= corners or j >= corners:
            return Surd(1)
        return step[abs(i - j)]

    def cost(group):
        total = Surd(0)
        for i in group:
            for j in group:
                if i != j:
                    total = total + distance(i, j)
        return total.times(Fraction(1, max(1, len(group) - 1)))
    wanted = (1 << corners) - 1
    target = cost(range(corners)) + cost(range(corners, n))
    seen, second = set(), None
    for g in range(1, 1 << n, 2):
        if g == wanted:
            continue
        one, two = members(g, n), [i for i in range(n) if not g >> i & 1]
        if not lone_allowed and 1 in (len(one), len(two)):
            continue
        key = (g & wanted, sum(i >= corners for i in one))  # the points at the center are all alike
        if key in seen:
            continue
        seen.add(key)
        other = cost(one) + cost(two)
        if not target < other:
            fail("example in the plane:", corners, center, one)
        second = other if second is None or other < second else second
    return target, second


def two_groups(values, cost, sizes=None):
    """All divisions of the row of values into at most two groups with their costs, best first."""
    n = len(values)
    result = []
    for g in range(1, 1 << n, 2):
        one, two = [values[i] for i in members(g, n)], [values[i] for i in range(n) if not g >> i & 1]
        if sizes is None or sorted((len(one), len(two))) == sorted(sizes):
            result.append((cost(one) + (cost(two) if two else 0), one, two))
    return sorted(result, key=lambda r: r[0])


def part_4():
    average = lambda g: Fraction(group_cost(g, 0), SCALE)
    best = two_groups([40, 41, 43, 50, 52], average)
    if best[0] != (10, [40, 41, 43], [50, 52]) or best[1][0] <= 10:
        fail("example with the five runners")
    # UIS: an optimal division that is not weakly sorted
    careful = lambda g: Fraction(group_cost(g, 0), SCALE) if len(g) > 1 else INFINITE
    costs = [(c, one) for c, one, two in two_groups([0, 1, 1, 2], careful) if c < INFINITE]
    if {c for c, one in costs} != {4} or [0, 2] not in [one for c, one in costs]:
        fail("example 0, 1, 1, 2")
    # fixed sizes 4 and 5 (from the paper that asked the question)
    best = two_groups([1, 1, 2, 2, 2, 2, 2, 3, 3], average, (4, 5))
    if best[0] != (Fraction(16, 3), [1, 1, 3, 3], [2] * 5) or best[1][0] <= best[0][0]:
        fail("example with fixed sizes")
    # everybody pays the sum of the distances instead of the average
    total = lambda g: sum(abs(u - w) for u in g for w in g)
    best = two_groups([0, 1, 1, 1, 2], total)
    if best[0] != (4, [0, 2], [1, 1, 1]) or best[1][0] != 6:
        fail("example with the sum")
    # average over all members, the agent itself included, and nobody may be alone
    whole = lambda g: Fraction(total(g), len(g)) if len(g) > 1 else INFINITE
    best = two_groups([0, 5, 5, 6, 6, 12], whole)
    if best[0] != (14, [0, 12], [5, 5, 6, 6]) or min(r[0] for r in best if r[1] + r[2] == [0, 5, 5, 6, 6, 12]) != Fraction(44, 3):
        fail("example with the average over all members")
    # average of the square roots of the distances: values 0, 9, 25 for 3, 16 and 2 agents
    root = {0: 0, 9: 3, 16: 4, 25: 5}

    def by_count(one):
        r, s, t = one
        m = r + s + t
        return Fraction(2 * (r * s * root[9] + s * t * root[16] + r * t * root[25]), m - 1) if m > 1 else 0
    pairs = [(by_count((r, s, t)) + by_count((3 - r, 16 - s, 2 - t)), (r, s, t)) for r in range(4) for s in range(17) for t in range(3)]
    least = min(pairs)[0]
    if least != 15 or {c for v, c in pairs if v == least} != {(3, 0, 2), (0, 16, 0)}:
        fail("example with square roots")
    # Figure 1, and a division for which no single cut is as good at all places (places are counted from 1)
    half = Fraction(1, 2)
    if runs_of("AABBBBAABB") != [(1, 4, 2, half), (6, 6, 6, Fraction(1, 6)), (7, 9, 8, Fraction(1, 3))]:
        fail("figure")
    k = lambda m, a: place_cost(m, a) / 2
    first = {c: k(9, 2) - k(c, min(2, c)) - k(9 - c, max(0, 2 - c)) for c in range(1, 9)}  # savings of the cuts at the place 2
    last = {c: k(9, 7) - k(c, min(7, c)) - k(9 - c, max(0, 7 - c)) for c in range(1, 9)}  # and at the place 7
    e = (k(9, 2) - k(4, 2) - k(5, 0), k(9, 7) - k(4, 2) - k(5, 5))
    if runs_of("AABBBBBAA") != [(1, 4, 2, half), (5, 8, 7, half)] or e != (Fraction(5, 12), Fraction(5, 12)):
        fail("example with nine agents")
    if max(first[c] for c in range(5, 9)) >= e[0] or max(last[c] for c in range(1, 5)) >= e[1]:
        fail("example with nine agents, single cuts")
    # the plane: a regular hexagon and six points at its center, an equilateral triangle and two points
    one, short, long = Surd(1), Surd(0, 1), Surd(2)
    hexagon, second = plane_example(6, 6, [None, one, short, long, short, one], True)
    if (hexagon.a, hexagon.b, second.a, second.b) != (Fraction(24, 5), Fraction(12, 5), Fraction(38, 5), Fraction(4, 5)):
        fail("costs for the hexagon")
    plane_example(3, 2, [None, short, short], False)
    print("examples: all as in the text", flush=True)


if __name__ == "__main__":
    part_1()
    part_2(12)
    part_3()
    part_4()
    print("CONFIRMED")
