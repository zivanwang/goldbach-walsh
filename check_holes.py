"""Exhaustive two-addition test using the exact-three-factor layer."""
import json
from pathlib import Path
from itertools import combinations
from collections import Counter

from check_bridges import np, layers, signs
from check_subsets import positive


def read(name):
    return json.loads(Path(__file__).with_name(name).read_bytes())


def law(V):
    positive(V, V @ V.T)


def examples():
    for row in read("diagonal.json"):
        if row["passes"]:
            continue
        n, t, c = row["n"], row["t"], row["separator"]
        T, P = layers(n)
        b = n.bit_length()-3
        F = signs(np.flatnonzero(P), b, t)[0]
        G = signs(np.flatnonzero(T), b, t)[0]
        assert all(type(v) is int for v in c) and sum(map(abs, c)) < 2**63
        z = np.array(c, dtype=np.int64)
        assert int((z @ F[1:]).min()) > 0
        law(G)
        print(n, t, F.shape[1], G.shape[1], int((z @ G[1:] < 0).sum()), flush=True)


def pairs():
    T, P = layers(24476)
    x = np.flatnonzero(T)
    p = 2*x+1
    F = signs(np.flatnonzero(P), 12)[0]
    G = signs(x, 12)[0]
    assert F.shape == (79, 140) and G.shape == (79, 315)
    proof = read("holes.json")
    z = read("singletons.json")+proof["bad"]
    assert len(z) == 1541
    assert all(len(row) == 78 and all(type(v) is int for v in row)
               and sum(map(abs, row)) < 2**63 for row in z)
    Z = np.array(z, dtype=np.int64)
    assert int((Z @ F[1:]).min()) > 0
    hit = (Z @ G[1:] > 0).astype(np.int64)
    # One witness must exclude both extra words at the same time.
    blocked = hit.T @ hit
    assert min(blocked.diagonal()) > 0
    accepted = [[i, j] for i, j in combinations(range(len(x)), 2) if not blocked[i, j]]
    assert len(accepted) == 106 and accepted == sorted(proof["pairs"])
    for edge in accepted:
        law(np.hstack([F, G[:, edge]]))
    freq = Counter(sum(accepted, []))
    assert len(freq) == 61
    assert [(int(p[i]), v) for i, v in freq.most_common(1)] == [(29, 51)]
    cover = set(proof["cover"])
    assert len(cover) == 7 and all(cover.intersection(e) for e in accepted)
    matching = proof["matching"]
    assert len(matching) == 7 and len(set(sum(matching, []))) == 14
    assert all(e in accepted for e in matching)
    extra = proof["extra"]
    assert not cover.intersection(extra) and len(set(extra)) == len(extra) == 3
    law(np.hstack([F, G[:, extra]]))
    print("24476 pairs", len(accepted), "vertices", len(freq),
          "minimum cover", sorted(p[list(cover)].tolist()), "extra", sorted(p[extra].tolist()))
    packing = proof["packing"]
    words = sum(packing, [])
    assert len(packing) == 24 and len(words) == len(set(words))
    assert min(words) >= 0 and max(words) < len(x)
    for group in packing:
        law(np.hstack([F, G[:, group]]))
    print("disjoint mixed repairs", len(packing), "distinct triples", len(words))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    examples()
    pairs()
