"""Falsification tests for the published rule certificates and witness checker."""

import json
import sys
from copy import deepcopy
from pathlib import Path

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D))
import certify
import chain
import discover
import independent
import witness273


def reject(call):
    try:
        call()
    except ValueError:
        return
    raise AssertionError("Corruption accepted")


def check():
    if not __debug__:
        raise SystemExit("Enable assertions")
    families = json.loads((D / "rules.json").read_bytes())
    assert families == discover.synthesize()
    assert certify.audit(families) == 34
    example = next(f for f in families if len(f["blocked"]) < f["period"])
    reject(
        lambda: certify.check(
            dict(
                example,
                blocked=list(range(1, example["period"] + example["start"] + 1)),
            )
        )
    )
    reject(lambda: certify.check(dict(example, prime=25)))
    reject(lambda: certify.check(dict(example, reachable=0)))
    reject(lambda: certify.audit(families + [example]))
    witnesses = json.loads((D / "cw273.json").read_bytes())
    witness273.verify(witnesses)
    bad = deepcopy(witnesses)
    bad[0]["plus"].pop()
    reject(lambda: witness273.verify(bad))
    bad = deepcopy(witnesses)
    bad[0]["minus"][0] = bad[0]["plus"][0]
    reject(lambda: witness273.verify(bad))
    reject(lambda: witness273.verify(witnesses[:3] + [witnesses[1]]))
    # Check equality of the two nonzero vertical layers in the representatives.
    for ref in witnesses:
        a = tuple(int(j in ref["plus"]) - int(j in ref["minus"]) for j in range(273))
        assert independent.correlation(a, 9)
        assert not any(discover.matches(f, 91, 2) for f in families)
        assert all(a[j] == a[(j + 91) % 273] for j in range(1, 273, 3))
    # Synthetic false rule from replacing [-2,2] with [-1,1].
    # A length-8 horizontal projection cannot have weight 9 at height one.
    # Fetch the control from a small complete search, avoiding any table dependency.
    from itertools import product

    rows = [a for a in product(range(-2, 3), repeat=5) if sum(z * z for z in a) <= 9]
    controls = set()
    for r in rows:
        horizontal = [0] * 8
        for g, z in zip(chain.cycles(8), r):
            for j in g:
                horizontal[j] = z
        if sum(horizontal) == 3 and chain.valid(horizontal, 3):
            assert max(map(abs, horizontal)) == 2
            controls.update(independent.direct(tuple(horizontal), 3)[1])
    assert len(controls) == 4
    for a in controls:
        witness273.check(a, 9)
    print("PASS 7 negative mutations and 4 order-24 controls")


if __name__ == "__main__":
    check()
