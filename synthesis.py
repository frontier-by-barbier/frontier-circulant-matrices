"""Search a bounded language of exact substitutions and proof decompositions."""

from dataclasses import asdict, dataclass
from functools import lru_cache
from itertools import product
from math import gcd, isqrt

import lift


@dataclass(frozen=True)
class Equation:
    length: int
    multiplier: int
    total: int
    a: int
    b: int
    c: int
    values: tuple
    center: tuple
    symmetric: bool = False


def rewrite(eq):
    # Transform X X* = a I + b X + c J by Y = (u X + v I + t J)/h.
    n = eq.length
    assert eq.total**2 == eq.a + eq.b * eq.total + n * eq.c
    choices = []
    rejected = {}
    for u, v, t, h in product(range(1, 4), range(-2, 3), range(-2, 3), range(1, 4)):
        if gcd(u, v, t, h) != 1:
            continue
        reason = None
        A = u * u * eq.a + v * v
        B = u * u * eq.b + 2 * u * v
        C = u * u * eq.c + 2 * t * (u * eq.total + v) + n * t * t
        raw = [u * x + t for x in eq.values]
        central = [u * x + t + v for x in eq.center]
        if v and not eq.symmetric:
            reason = "needs inverse symmetry"
        elif B:
            reason = "residual variable"
        elif any(x % h for x in raw + central) or A % (h * h) or C % (h * h):
            reason = "nonintegral"
        if reason:
            rejected[reason] = rejected.get(reason, 0) + 1
            continue
        alphabet = sorted({x // h for x in raw + central})
        vals = sorted({x // h for x in raw})
        cen = sorted({x // h for x in central})
        total = (u * eq.total + v + n * t) // h
        a, c = A // (h * h), C // (h * h)
        assert total**2 == a + c * n
        parity = (
            n % 2 == 1 and all(z % 2 for z in vals) and all(z % 2 == 0 for z in cen)
        )
        # Exact ordering, no interpolation or success labels.
        rank = (
            alphabet[-1] - alphabet[0],
            a + c,
            abs(total),
            total < 0,
            h,
            u,
            abs(v) + abs(t),
        )
        choices.append(
            (
                rank,
                dict(
                    u=u,
                    v=v,
                    t=t,
                    h=h,
                    a=a,
                    c=c,
                    total=total,
                    parity=parity,
                    alphabet=alphabet,
                    central=cen,
                    ordinary=vals,
                ),
            )
        )
    if not choices:
        raise ValueError("no valid substitution")
    return min(choices, key=lambda x: x[0])[1], len(choices), rejected


def decode(eq, trans, y):
    u, v, t, h = [trans[k] for k in ("u", "v", "t", "h")]
    x = []
    for j, z in enumerate(y):
        a, b = divmod(h * z - t - v * (j == 0), u)
        if b or a not in (eq.values if j else eq.center):
            return None
        x.append(a)
    return tuple(x)


@lru_cache(None)
def option_budget(weights, limit, bounds):
    if not weights:
        return 1
    w = weights[0]
    t = isqrt(limit // w)
    count = 0
    for z in range(max(-t, bounds[0]), min(t, bounds[1]) + 1):
        count += option_budget(weights[1:], limit - w * z * z, bounds)
        if count > 500000:
            return count
    return count


def tractable(n, m, p, energy, bounds):
    for g, group in zip(lift.orbits(m, p), lift.partition(n, m, p)):
        if (
            len(group) > 15
            or option_budget(tuple(z for i, z in group), energy // len(g), bounds)
            > 500000
        ):
            return False
    return True


@lru_cache(None)
def restricted_count(lengths, total, E, bounds):
    if E < 0:
        return 0
    if not lengths:
        return int(total == E == 0)
    if abs(total) > E or sum(lengths) * E < total * total:
        return 0
    l = lengths[0]
    t = isqrt(E // l)
    return sum(
        restricted_count(lengths[1:], total - l * z, E - l * z * z, bounds)
        for z in range(max(bounds[0], -t), min(bounds[1], t) + 1)
    )


def propose(eq, cap=600000, seed=None):
    n, p = eq.length, eq.multiplier
    assert n > 1 and gcd(n, p) == 1
    T, number, reasons = rewrite(eq)
    root = T["total"]
    available = {1: ({(root,)}, [], 0)}
    trace = []
    executed = []
    if seed:
        # A separately verified proof may supply an expensive intermediate node.
        size, rows = seed
        assert n % size == 0 and rows
        available[size] = (rows, [size], 0)
    for k in range(2, n + 1):
        if n % k or k in available:
            continue
        degree = n // k
        off = degree * T["c"]
        energy = T["a"] + off
        bound = isqrt(energy)
        bounds = (
            max(-bound, min(T["alphabet"]) * degree),
            min(bound, max(T["alphabet"]) * degree),
        )
        options = []
        for m, (rows, path, spent) in available.items():
            if k % m:
                continue
            if not tractable(k, m, p, energy, bounds):
                trace.append([k, m, "block limit"])
                continue
            cost = lift.cost(k, m, p, energy, bounds, rows, T["parity"])
            trace.append([k, m, cost])
            if cost <= cap:
                options.append((cost + spent, len(path), m, cost))
        if not options:
            continue
        best, _, m, cost = min(options)
        parent, path, spent = available[m]
        rows, tested = lift.solve(
            k, m, p, energy, bounds, parent, off, cap, T["parity"]
        )
        assert tested == cost
        executed.append([k, m, cost, len(rows)])
        available[k] = (rows, path + [k], best)
    if n not in available:
        raise OverflowError((n, trace))
    rows, path, spent = available[n]
    Y = {lift.expand(n, p, r) for r in rows}
    answers = {x for y in Y if (x := decode(eq, T, y)) is not None}
    # A model is checked against the original equation after the inverse mapping.
    for x in answers:
        assert sum(x) == eq.total and all(x[i] == x[(i * p) % n] for i in range(n))
        assert not eq.symmetric or all(x[j] == x[-j] for j in range(n))
        assert all(
            sum(x[i] * x[i - j] for i in range(n))
            == eq.c + eq.b * x[j] + eq.a * (j == 0)
            for j in range(n)
        )
    direct = restricted_count(
        tuple(sorted(map(len, lift.orbits(n, p)), reverse=True)),
        root,
        T["a"] + T["c"],
        (min(T["alphabet"]), max(T["alphabet"])),
    )
    return answers, dict(
        equation=asdict(eq),
        transform=T,
        accepted_transforms=number,
        rejections=reasons,
        trace=trace,
        path=path,
        candidate_tests=spent,
        direct=direct,
        solutions=len(answers),
        executed=executed,
    )


def matrix(n):
    return Equation(n, 3, 9, 81, 0, 0, (-2, -1, 0, 1, 2), (-2, -1, 0, 1, 2))


def signals(n):
    return Equation(n, 2, -1, n + 1, 0, -1, (-1, 1), (-1, 1))


def graphs(n):
    assert n % 4 == 1
    return Equation(
        n, -1, (n - 1) // 2, (n - 1) // 4, -1, (n - 1) // 4, (0, 1), (0,), True
    )
