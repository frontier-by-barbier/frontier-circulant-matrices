"""Independent classification by four signed support sets in C2 times Cw.

Place this file and classaudit.cpp beside audit.cpp and classes.csv.
Run python3 -B classaudit.py. All columns are checked offline using
fingerprints of the 121 examples in Dan Gordon's catalogue. To verify the
fingerprints from the original catalogue, add --catalogue /path/to/cwm.json.
No data are downloaded by this program.

Catalogue and original data
https://dmgordon.org/circulant-weighing-matrices/
https://raw.githubusercontent.com/dmgordo/circulant-weighing-matrices/27614ed6170fe2138fa05e2a40ddfda6fd782f89/cwm.json
Git blob cdf59053127108c4591a1e842a89cfd024a14b4e

The projection argument and two-character lift are given in audit.md.
This checker reconstructs normalized rows, acts directly on all four
support sets, and checks the autocorrelation of a representative from
every orbit with exact integer arithmetic.
"""

import argparse
import csv
import json
import os
import shlex
import shutil
import subprocess
import tempfile
from collections import Counter
from hashlib import sha1, sha256
from math import gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CATALOGUE_SHA256 = "e07edd6cb2ca5a7fd97a15c348818f5c12d05af655c5cb880c8e3082238ee2dd"


# Each key is (order, square root of the weight). The values are SHA-256
# fingerprints in the same order as the records in the pinned catalogue.
FINGERPRINTS = {
    (42, 4): ("26eb18e0e587ff3bf0d6f6c2523ac29ebfd585474ff5bc24b39720972d3bbf9a",),
    (62, 4): (
        "072d5f83d66a8645de9222599b1d0d21bcfd42ffb2f982dd3d35c231dd4eee92",
        "61ca0353632b31c165ec9b904231dcc47e92a2c46c1a6a30beb88cdd3d181ab8",
        "072d5f83d66a8645de9222599b1d0d21bcfd42ffb2f982dd3d35c231dd4eee92",
        "61ca0353632b31c165ec9b904231dcc47e92a2c46c1a6a30beb88cdd3d181ab8",
    ),
    (62, 5): (
        "7072f2a271a825c22579b6d8f071fe1094b0040d2e6aabc7beeb3c1388ca0d99",
        "f31a689313e883fa65e775da424e81cf22f24c2160386fdb614d335897e10f85",
        "267fe8a81405740c905a65c00a940abd15add7e68bc26393a79fa2c72a8a3844",
        "2afbee315ca08e4fd6356e9cce7669ea582f73925c5222219c4731607ab67810",
        "98d04ec3e7f4875f8842af08091f9dff2446889110efce93c08abf070739e045",
        "d24ef3922572a381f8807d45af657d4c68eae64076339d89c1fc705cd265ecb2",
        "0d6612c93a9a089eb63aa346f09fa130cc60d7ac324395ca4009d6b87facd3a1",
        "017202e365a49041c9a8d04310144e6769b8cba64bf2a69b6e549efe4874d5c4",
    ),
    (70, 4): ("4e705b9f3f7685e34a561131f69f2df25f72a01dfaa1421b608894c04538bc93",),
    (98, 4): ("ab991cdcd6ce881440f5808aed3a41dc3b7ccfc729ab066f55af7fd3b4f75d98",),
    (126, 4): ("d5a39442f36a59f3693a15164533ab946d38132f0e9b7fa35cb3ef43d5e8390c",),
    (126, 8): ("81033e39afe1b1fb725aaa2263a7c8e8d1d23e6bb7980c33c41690b49687ec66",),
    (130, 6): (
        "fedf8f389ef02e86c7d858e6f818a8f905aa97a33ccea2ecbb776491119e6702",
        "015ed79d6290699bbad0fb6828f41b1f040ce41fbf5e615433d7d8c6a975bdd4",
    ),
    (142, 5): (
        "49df86643543f942666200a7f1b680e986e40b3f404739e324cb27dd11ec953b",
        "3c7dd928c29c980bf8644527c8575be0de96a43bf6546e146ebdfb5daad1bd1a",
    ),
    (142, 10): ("8565d762ba0132714f897fcb202c8941d942c875d793f36fcaad77f14ac15af4",),
    (146, 8): ("47609384aa8ccc0d0fbced8c56c1da78f104295d828e421de979c6699bd73193",),
    (154, 4): ("cf12790bfe5d5ad82f4c34a8284d0b239b81f8a64b0f6ad193938c717757fb98",),
    (182, 4): ("590dd281088604375e3d1ce0c0631e73a5af11f8c3e3160e906ae93fb2f51bf6",),
    (182, 9): (
        "c147cd0e4b7512b71afe62bff2360325f932cf2c78887423789c6e159f5fabcc",
        "13c40f77177daf8f707affc18ecf3e40fb72b1a3c478d881973e7a1e619a3203",
        "7568fcb2471d36eea251e2f30bf5353f18be78e28ebf03d623eff2aa7c093c6c",
        "231c2edfe1546c63925ca453111744416e9e602d1a5fc46af26e90bfdac5a9ef",
    ),
    (186, 8): (
        "90b2389899973bce479e3088d4dbf5854cb4cb823dde1b27e9aba0de942621fe",
        "9547db1d421cc71abed032c8bd3252198479c12548b335840d3c4472bd397587",
    ),
    (198, 10): ("93c99e427c581321a57c6a15a6a1060a5b947316704de4a6a510766437a9135a",),
    (210, 4): ("2bfd787cba14e4799c1a4675c8f95a247bddc549e50a474919da625503fe767d",),
    (210, 8): ("40e18dddb894bdca050c4fe0ee29a3449e8f56d6d75887ec8daa374c3f5ea865",),
    (238, 4): ("5507c2b4f484cd2afbfbc8bfc152cea85deb08e092a36f0123b0a75c04a0bf6e",),
    (254, 8): (
        "afb06c6b8b9189ee46435e786a5f84be270fd090829cb5b2ea9679dd7e61285d",
        "953b8a098f3d8cbda9bfb6c84fa51dd7c0a73ce9c67c127aef69573d7dfbca76",
        "6c48f4e5b7ede495d85ae96ed1478609bcd9201e63947b0a9c93d89e948328b8",
        "2c1fc48f0e36b4eeb65099f8b6f63f13afb3894eec3ade98bb49d3266bc12052",
        "fe2305a1fcd7c757c1b5163773cb6d198bd82bef2e86d2bfe70952fe66029d77",
        "ce3d7f90bb94774834d97d9fd60bd842683222fad3a4043228c969bd6f7eb746",
        "283220193f221727ccf84eeb5ad5c9eb3e099da51bd3660c06a8a6798b170bf6",
        "21e0061b784792cbb0c5faed6084d74400523af32d902b20a1e3c7c544f9b603",
        "b1a68de181b13d3928031d94f1a640f46d1ff1fc63db796f1ed8d40a3eb794ea",
        "e151bd52be880387bca721c2c7cc58fcd40529a78dd6efbc117d85e44ae760fe",
        "416cfbe918a6a2689cda4ed4ad04fbd9dabaa5087f1bfef764558e63f8ae644d",
        "208aa8b3083a01d25fc28ad528b372db188a46e55c7c237d1f4c0f3a84821fc6",
        "e567d19b88c3ca30611b65ad05f5560b9e7a09ebb6ecf35ed581041f1251ee88",
        "0d7ac9992354e12e89469e0eb3b65c9e85736af243e79f3cb91b9e48022ec008",
        "afb06c6b8b9189ee46435e786a5f84be270fd090829cb5b2ea9679dd7e61285d",
        "2c1fc48f0e36b4eeb65099f8b6f63f13afb3894eec3ade98bb49d3266bc12052",
        "6c48f4e5b7ede495d85ae96ed1478609bcd9201e63947b0a9c93d89e948328b8",
        "953b8a098f3d8cbda9bfb6c84fa51dd7c0a73ce9c67c127aef69573d7dfbca76",
        "283220193f221727ccf84eeb5ad5c9eb3e099da51bd3660c06a8a6798b170bf6",
        "ce3d7f90bb94774834d97d9fd60bd842683222fad3a4043228c969bd6f7eb746",
        "fe2305a1fcd7c757c1b5163773cb6d198bd82bef2e86d2bfe70952fe66029d77",
        "21e0061b784792cbb0c5faed6084d74400523af32d902b20a1e3c7c544f9b603",
        "416cfbe918a6a2689cda4ed4ad04fbd9dabaa5087f1bfef764558e63f8ae644d",
        "e151bd52be880387bca721c2c7cc58fcd40529a78dd6efbc117d85e44ae760fe",
        "b1a68de181b13d3928031d94f1a640f46d1ff1fc63db796f1ed8d40a3eb794ea",
        "0d7ac9992354e12e89469e0eb3b65c9e85736af243e79f3cb91b9e48022ec008",
        "e567d19b88c3ca30611b65ad05f5560b9e7a09ebb6ecf35ed581041f1251ee88",
        "208aa8b3083a01d25fc28ad528b372db188a46e55c7c237d1f4c0f3a84821fc6",
    ),
    (266, 4): ("4d7afdc65ffc98e4d910498110680b9c6af8f6918a6eee060525c25c8aa2108f",),
    (286, 6): ("99c04e28de341a529dd0e7d8d35f548bd53f986e3b78ae1a1b3c542397e72c69",),
    (294, 4): ("7b311ee7e0711abc6172c66e0e782065d944fca275ffac483d768c111fc97b16",),
    (294, 8): ("84bb26aabf37f497e659aa1bee938ea67202762567bd66320d8fc815d51f362d",),
    (310, 8): ("b2cfa6a0f1fa93dbed9ed612a0a36253e757cc2c7469e7fe66d6366fa0f05322",),
    (322, 4): ("d0697705fcb44ee6038187fb57a4a7276afb8927ccc0e26b70a0dc942eb201e2",),
    (338, 6): ("2b425be176d193ce14f7c46008acdd4521644582854b0cbea0e4939e06030b7b",),
    (350, 4): ("290d78401ca9e6fa31a6efbfadca71fcdc1b83ae16ae4dba9a58d1f613052b6a",),
    (378, 4): ("a5b0a2c335731bf51fa5e514480c8911972df086bc34444552f366527a958a32",),
    (378, 8): ("29986623e066448ea41abc7958927e4bb3a597df2016f8ee7eae1095b9ddff0f",),
    (406, 4): ("91e3d1e958127c0d3201fbad4f1ac2eb87c65e77a741765c809bafea65978c4c",),
    (434, 4): ("062f0a1ef88254a41cdd37d620c186cf5a4071c19184b8ee4ccb6af474f0a76c",),
    (434, 8): (
        "f54151833d1bf891eb94e467fc4e5ae6093a75894b93fc73dd9af11d79df134b",
        "057954ba3dca8d71c8f4dd528a59f77fcbafdf80b679fd726def285faf7b214a",
    ),
    (438, 16): ("be226e0c099821f9f6282b9d498d981626ff5013b46541685ad478a06396bc29",),
    (462, 4): ("246406ec216d1789b0fa50680635c9c06799f1c4c6ba19bb96af179116b2b04f",),
    (462, 8): ("1aed9ca269ef24422a892e5f4c18834ded63e16bf23ff25fc0bccf73db3b1195",),
    (490, 4): ("6d2c1aa867737134db4523b05e83c71db5562f2d2dc6f68bece6924cf5210848",),
    (494, 6): ("6f8f1087b82ca817ffd78ef95d7ccb349aea58d016d928d915641dc8c6d9306b",),
    (518, 4): ("d636dcc7c743c2fe91ea0b46743b111ecb2220b94aba43f14b6bfae52fb6067f",),
    (546, 4): ("ba0ce570ff4d6d33ee14914a62f76d1133ba7a6cd9671f5a07e52c828b75f3ee",),
    (546, 8): ("0c63eb27651a836a2cf15067b0480f32835eb016004d58d30b1ad2051f61ce4e",),
    (558, 8): (
        "d27eea07de5c4e9fe70c2f68228adf87b95a615f066c3204b2123743e3836c7b",
        "e45ed49742d08b2db69068aef2cbc261e3e49eb44960885496762c896ad418ef",
    ),
    (574, 4): ("e46f1e24b358ae1bcd47caf8d1d282e3e45b82b0164d7b98f6903c6c8a44627b",),
    (594, 10): ("e311d5cd91a2660c6b70a8caa09035e457344aaf630edf85bdb8f74da5d79f0d",),
    (598, 6): ("8fe365155a39b0c2e9fcdd5adc573babdd3ebc177f32f2aea8432f2c66872464",),
    (602, 4): ("60fb226c617ba02e35aa36b89a456adacdd3323580396f6cfa29e09f2d37e10e",),
    (630, 4): ("2852b0cd13de7a3c957e127332f2515615985c7b585ee7e82bd81f00733a6d76",),
    (630, 8): (
        "3bd628be54317e85194968a748ddfa098b84a2ace58bb0e22782591dee69648c",
        "b0a3153a792b5e0fc622f09eaa6a022e5ff7949b22d2bf30278ed125c8092178",
        "dcd613b8db384a785bb0327395d9ad25df9b1475d133a648439331c6fe9c2291",
    ),
    (650, 6): ("7f950343e14b9d043a24d2ab3994cf5616395bdda82a75f43ad1de08d3796ac0",),
    (658, 4): ("8f82fb0d0f23f4b63b2848796c888ab1aa179f36dc911ed9f2053206a15f9a39",),
    (682, 8): ("23102f503ecf0aa88a462740d639eafe7fe88388da2d4c3b4d55dacda7dc57a8",),
    (686, 4): ("be6f4f961a63fc64518ee77c0ecbfeaa6751857b91005f70cb779240ed9c0fd5",),
    (714, 4): ("eacc8ab77375a96774df1225c5c348bba829c995e22aad0204a53d47aa45474c",),
    (714, 8): ("379359e8c7114cca1eabe3217598624bea0ff676851b39d7bffd21319dddeaaf",),
    (726, 10): ("98249a6d88468084d4ddba4246b5d64d24d7fb5d630afc1872c633ec4569d031",),
    (730, 16): ("9717cb9e339d8db41646f008dddc12f0ed1b7920278be68bb6c8059ba8e50d97",),
    (742, 4): ("b25cbace96eb006a781213888155fa06437c4e752d46cc7fccc1d09f19b38c8f",),
    (754, 6): ("85fad6a35d27f506c34894194dc18052173cd17f044a5fa060076a663bc8e20c",),
    (770, 4): ("25e4f2cb7715444fa6813391f7fcbad02b5a5628f520bfabce298fbff5321c31",),
    (798, 4): ("dbec6965ebb9d08a59dce886047c01437cd55cac22dd9ce7a7e6bac901e1b645",),
    (798, 8): ("ea003990239b5f5f0a2cb638ab712f40c846c48a96a0a4f8439e2c6df5578c39",),
    (806, 8): ("275b81f06a3a1b8b8473ef567116f2a9c032c07de916071b8de004f353621e81",),
    (826, 4): ("bc275013ba03bccd46ae16234aa8934bae7752d6b882d006d75982723ff63a81",),
    (854, 4): ("38b92993ecfbf335faff41a175004a4ab71c4e0b8696b0cc60be5be42ddef2ae",),
    (882, 4): ("f30b4bd46651f41918d120f25724b415829b50e8fc2fce6d08f996d0fd4dc627",),
    (882, 8): ("5486b4da154619de62e4c7b7ae21dd953ffc7b3ef0b05e33bb9132ebcbec73a9",),
    (910, 4): ("1ed6da06fb807dde8de07894fc79fd55fa142c2fec1f9f566cf45e333270af04",),
    (930, 8): (
        "fb7499e182454c001bcc474d4a27e7f67ce62c90925e6b0a76ea502d751c954a",
        "d444109ae52bff1aa16ae2b568cf06f9699de447ae64bf46c55548f521545d30",
    ),
    (938, 4): ("ecf220c75896ec875615eab17a631a5f4c85d37a30d8b36afb1465bd4a7dbfea",),
    (962, 6): ("d147bde2324a3395eed2f950dabf30fa3e27e96fc04ef3819f6a0aa632dacfdf",),
    (966, 4): ("df15adf8b2212d6e04f55126ca8b06d7c5b34d148f0f8713d5310eca7cca0c0a",),
    (966, 8): ("72d326894346f98f8e537eaf76b2d4d4eb73070feec7404b639fcab3d8bcadff",),
    (994, 4): ("64dc827ad2dfe595a8b9f4bcc11c5245f7d7f13191beac58c6344bac62807fb7",),
}


def compile_checker(tmp):
    cxx = (
        os.environ.get("CXX")
        or shutil.which("c++")
        or shutil.which("g++")
        or shutil.which("clang++")
    )
    if not cxx:
        raise SystemExit("Specify a C++17 compiler or use --binary")
    command = [cxx] if Path(cxx).is_file() else shlex.split(cxx, posix=os.name != "nt")
    exe = Path(tmp) / ("classaudit.exe" if os.name == "nt" else "classaudit")
    subprocess.run(
        [*command, "-O3", "-std=c++17", str(ROOT / "classaudit.cpp"), "-o", str(exe)],
        check=True,
    )
    return str(exe)


def positions(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def rotate(mask, d, w):
    return ((mask << d) | (mask >> (w - d))) & ((1 << w) - 1)


def row_sets(case):
    """Four bit sets in the order even positive, even negative, odd positive, odd negative."""
    w = case["w"]
    s = case["s"]
    projections = []
    for encoded in case["rows"]:
        assert len(encoded) == w and set(encoded) <= set("01234")
        projections.append(
            tuple(
                sum(1 << j for j, c in enumerate(encoded) if c == value)
                for value in "3140"
            )
        )
    all_rows = set()
    for i, j, d in case["proper"]:
        ap, an, at, au = projections[i]
        bp, bn, bt, bu = (rotate(v, -d % w, w) for v in projections[j])
        assert (ap | an) == (bp | bn) and not (at | au) & (bt | bu)
        masks = (
            at | bt | (ap & bp),
            au | bu | (an & bn),
            at | bu | (ap & bn),
            au | bt | (an & bp),
        )
        ep, en, op, on = masks
        assert not ep & en and not op & on
        assert sum(q.bit_count() for q in masks) == s * s
        assert ep.bit_count() - en.bit_count() == s and op.bit_count() == on.bit_count()
        assert masks not in all_rows
        all_rows.add(masks)
    return all_rows


def normalize(masks, s, w):
    ep, en, op, on = masks
    a = ep.bit_count() - en.bit_count()
    b = op.bit_count() - on.bit_count()
    assert abs(a + b) == abs(a - b) == s
    if a + b < 0:
        ep, en, op, on = en, ep, on, op
    if ep.bit_count() == en.bit_count():
        ep, en, op, on = op, on, ep, en
    assert ep.bit_count() - en.bit_count() == s and op.bit_count() == on.bit_count()
    mu = (
        sum(positions(ep))
        + sum(positions(op))
        - sum(positions(en))
        - sum(positions(on))
    )
    d = -mu * pow(s, -1, w) % w
    return tuple(rotate(v, d, w) for v in (ep, en, op, on))


def validate(masks, s, w):
    n = 2 * w
    assert normalize(masks, s, w) == masks
    # Reduction modulo b^n-1 folds ordinary multiplication into cyclic
    # convolution. The correlation coefficients are bounded by s^2<b-1.
    bits = (s * s + 1).bit_length()
    f = g = 0
    support = []
    for part, mask in enumerate(masks):
        for r in positions(mask):
            i = r if r % 2 == part // 2 else r + w
            v = 1 if part % 2 == 0 else -1
            f += v << (bits * i)
            g += v << (bits * (-i % n))
            support.append(i)
    assert len(set(support)) == len(support) == s * s
    assert gcd(n, *(i - support[0] for i in support)) == 1
    assert (f * g - s * s) % ((1 << (bits * n)) - 1) == 0


def fingerprint(masks, w):
    # Even-positive, even-negative, odd-positive and odd-negative bitsets,
    # each little-endian and padded to ceil(w/8) bytes after centering.
    return sha256(
        b"".join(mask.to_bytes((w + 7) // 8, "little") for mask in masks)
    ).hexdigest()


def original_hashes(db, n, s):
    w = n // 2
    record = db["CW(%d,%d)" % (n, s)]
    out = []
    for p, m in record["sets"]:
        assert len(set(p + m)) == len(p + m) == s * s
        assert 0 <= min(p + m) <= max(p + m) < n
        masks = tuple(
            sum(1 << (i % w) for i in v if i % 2 == h) for h in (0, 1) for v in (p, m)
        )
        norm = normalize(masks, s, w)
        validate(norm, s, w)
        out.append(fingerprint(norm, w))
    return tuple(out)


def catalogue_classes(db, n, s, owner):
    fingerprints = FINGERPRINTS.get((n, s))
    if db is not None:
        original = original_hashes(db, n, s)
        if fingerprints is not None:
            assert original == fingerprints, (n, s, "source fingerprint mismatch")
        fingerprints = original
    assert fingerprints, (n, s, "Missing fingerprint or external catalogue")
    required = set(fingerprints)
    found = {}
    for row, i in owner.items():
        h = fingerprint(row, n // 2)
        if h in required:
            assert h not in found
            found[h] = i
    assert set(found) == required, (n, s, "Unaccounted catalogue row")
    return len(fingerprints), len(set(found.values()))


def check_rows(records, n, s, owners, partners, sizes):
    """Match published rows by orbit membership, with no common canonicalizer."""
    w = n // 2
    labels = {}
    for r in records:
        word = r["row"]
        assert len(word) == n and set(word) <= set("0+-")
        x = tuple(
            sum(1 << (i % w) for i in range(h, n, 2) if word[i] == sign)
            for h in (0, 1)
            for sign in "+-"
        )
        validate(x, s, w)
        name, orbit = int(r["id"]), owners[x]
        assert name not in labels and int(r["multiplicity"]) == sizes[orbit]
        labels[name] = orbit
    assert set(labels) == set(range(1, len(partners) + 1))
    assert set(labels.values()) == set(range(len(partners)))
    for r in records:
        assert labels[int(r["partner"])] == partners[labels[int(r["id"])]]


def classify(case, db=None, records=None):
    n, s, w = (case[x] for x in ("n", "s", "w"))
    assert n == 2 * w and w % 2 == 1 and gcd(s, w) == 1
    good = row_sets(case)
    # Odd units modulo 2w act as the full unit group modulo w on each
    # of the four sets. Normalized rows have no remaining translations.
    units = [u for u in range(1, w) if gcd(u, w) == 1]
    owners = {}
    reps = []
    for x in sorted(good):
        if x in owners:
            continue
        validate(x, s, w)
        elements = [tuple(positions(v)) for v in x]
        orbit = {
            tuple(sum(1 << (i * u % w) for i in indices) for indices in elements)
            for u in units
        }
        assert orbit <= good and not (orbit & owners.keys())
        for y in orbit:
            owners[y] = len(reps)
        reps.append(x)
    assert len(owners) == len(good) > 0
    # The alternating sign character exchanges positive and negative
    # entries on the odd layer before the common re-centering.
    partners = []
    for ep, en, op, on in reps:
        q = normalize((ep, en, on, op), s, w)
        partners.append(owners[q])
    assert all(partners[p] == i for i, p in enumerate(partners))
    sizes = Counter(owners.values())
    if records is not None:
        check_rows(records, n, s, owners, partners, sizes)
    result = dict(
        n=n,
        k=s * s,
        w=w,
        orbits=case["orbits"],
        candidates=case["candidates"],
        projections=len(case["rows"]),
        parity=case["matched"],
        proper=len(good),
        improper=sum(case["improper"].values()),
        affine=len(reps),
        with_sign=sum(i <= p for i, p in enumerate(partners)),
        fixed=sum(i == p for i, p in enumerate(partners)),
        sizes=" ".join(
            "%dx%d" % (v, u) for u, v in sorted(Counter(sizes.values()).items())
        ),
    )
    result["known"], result["represented"] = catalogue_classes(db, n, s, owners)
    return result


def parameters(r):
    n = int(r["n"])
    s = int(r["s"]) if "s" in r else isqrt(int(r["k"]))
    return n, s


def verify(q, r):
    assert parameters(r) == (q["n"], isqrt(q["k"]))
    expected = dict(
        n=q["n"],
        k=q["k"],
        assignments=q["candidates"],
        projections=q["projections"],
        normalized=q["proper"],
        positive_sum=q["n"] * q["proper"],
        affine=q["affine"],
        with_alternation=q["with_sign"],
        listed=q["known"],
        represented=q["represented"],
    )
    assert set(expected) == set(r), "Unexpected classes.csv header"
    for key, value in expected.items():
        assert int(r[key]) == value, (q["n"], q["k"], key, r[key], value)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--table", type=Path, default=ROOT / "classes.csv")
    parser.add_argument("--catalogue", type=Path)
    parser.add_argument("--rows", type=Path, help="Match all class representatives")
    parser.add_argument("--only", nargs=2, type=int, metavar=("ORDER", "WEIGHT"))
    parser.add_argument(
        "--write", type=Path, help="Create a fresh CSV of independently computed values"
    )
    opts = parser.parse_args()
    db = None
    if opts.catalogue:
        data = opts.catalogue.read_bytes()
        assert sha256(data).hexdigest() == CATALOGUE_SHA256
        assert (
            sha1(b"blob " + str(len(data)).encode("ascii") + b"\0" + data).hexdigest()
            == "cdf59053127108c4591a1e842a89cfd024a14b4e"
        )
        db = json.loads(data)
    with opts.table.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len({parameters(r) for r in rows}) == len(rows) > 0
    if db is None:
        assert {parameters(r) for r in rows} == set(FINGERPRINTS), (
            "Expected the full pinned class table"
        )
    certificates = {}
    if opts.rows:
        with opts.rows.open(encoding="utf-8-sig", newline="") as f:
            for x in csv.DictReader(f):
                n, k = int(x["n"]), int(x["k"])
                assert k == isqrt(k) ** 2
                certificates.setdefault((n, isqrt(k)), []).append(x)
        assert set(certificates) == {parameters(r) for r in rows}
    if opts.only:
        rows = [
            r
            for r in rows
            if (parameters(r)[0], parameters(r)[1] ** 2) == tuple(opts.only)
        ]
        assert len(rows) == 1
    out = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(opts.binary.resolve()) if opts.binary else compile_checker(tmp)
        proc = subprocess.Popen(
            [exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
        )
        try:
            for i, r in enumerate(rows, 1):
                proc.stdin.write("%d %d\n" % parameters(r))
                proc.stdin.flush()
                obj = json.loads(proc.stdout.readline())
                result = classify(obj, db, certificates.get(parameters(r)))
                verify(result, r)
                out.append(result)
                if i % 10 == 0 or i == len(rows):
                    print("Verified", i, "of", len(rows), flush=True)
            proc.stdin.close()
            assert proc.wait() == 0
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait()
    if opts.write:
        with opts.write.open("x", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=out[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(out)
    print(
        "Totals",
        {
            k: sum(item[k] for item in out)
            for k in (
                "proper",
                "improper",
                "affine",
                "with_sign",
                "known",
                "represented",
            )
            if k in out[0]
        },
    )
    if len(out) == 1:
        print(out[0])


if __name__ == "__main__":
    main()
