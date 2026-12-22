"""Off-center panel identities, a collision, and three real prime tests.

Run python -B check_panels.py with NumPy and assertions enabled.
This verifies finite statements only. See panels.md and blocks.md.
"""
from itertools import combinations, product
from pathlib import Path
import json

from check_pairs import fwht, np, table


def panels(a, b, size, k):
    """Group observed records by panel and color. No term at i=j is formed."""
    assert len(a) == len(b) and len(a) % size == 0 and 1 <= k <= size
    a, b = a.reshape(-1, size), b.reshape(-1, size)
    out = np.zeros((len(a), k, k), dtype=np.int64)
    color = np.arange(size)*k//size
    for gap in range(1, size):
        r, s = color[:-gap], color[gap:]
        for masks, labels in [(a[:, :-gap] & b[:, gap:], k*r+s),
                              (a[:, gap:] & b[:, :-gap], k*s+r)]:
            row, col = np.nonzero(masks)
            bins = np.bincount(row*k*k+labels[col], minlength=len(a)*k*k)
            out += bins.reshape(out.shape)
    return out


def defect(c):
    x, y = c[0]
    z, w = c[1]
    return y*z-x*w


def recover(c):
    # None means no available opposite anchor for at least one color.
    result = []
    for i in range(len(c)):
        candidates = set()
        for j in range(len(c)):
            for k in range(len(c)):
                if len({i, j, k}) != 3 or not c[k][j]:
                    continue
                value, rem = divmod(c[i][j]*c[k][i], c[k][j])
                assert rem == 0 and value >= c[i][i]
                candidates.add(value-c[i][i])
        if not candidates:
            return None
        assert len(candidates) == 1
        result.append(candidates.pop())
    return result


def exact_small():
    # Use an independent direct enumeration of off-center records.
    counts = [0, 0, 0]
    for size in range(3, 8):
        sets = [tuple(i for i in range(size) if mask >> i & 1)
                for mask in range(1 << size)]
        for a, b in product(sets, repeat=2):
            hit = set(a).intersection(b)
            off = [(i, j) for i in a for j in b if i != j]
            for k in (2, 3):
                c = [[0]*k for _ in range(k)]
                r = [0]*k
                for i, j in off:
                    c[i*k//size][j*k//size] += 1
                for i in hit:
                    r[i*k//size] += 1
                if k == 2:
                    d = defect(c)
                    assert d == r[0]*c[1][1]+r[1]*c[0][0]+r[0]*r[1]
                    assert d >= 0 and (not d or hit)
                    if c[0][0] and c[1][1]:
                        assert bool(d) == bool(hit)
                        counts[1] += 1
                else:
                    pred = recover(c)
                    if pred is not None:
                        assert pred == r
                        counts[2] += 1
            counts[0] += 1
    print("exhaustive: total / positive diagonals / decoded", counts)


def collision():
    # Both lists in each example are the same set of three-bit words.
    a, b = (1, 2, 4, 7), (1, 4, 6, 7)
    def rows(s):
        return [sum(i-j == h for i in s for j in s) for h in range(-6, 7)]
    assert rows(a) == rows(b)
    for j, k in combinations(range(3), 2):
        assert len({(i >> j & 1, i >> k & 1) for i in a}) == 4
    assert not any((i & 5) == 0 for i in b)
    print("matching counts including center", rows(a))


def precision_example():
    # Four equal quarters. Each of four labels is the parity of three bits.
    d = 4096
    x = np.arange(d, dtype=np.int64)
    label = np.zeros(d, dtype=np.int64)
    for bit in range(12):
        label ^= ((x >> bit) & 1) << (bit//3)
    u = (label & 3) == 0
    v = (label >> 2) == 0
    w = (label & 3) == 1
    good = u & v
    assert not (u & w).any()
    assert [int(k.sum()) for k in (u, v, w, good)] == [1024, 1024, 1024, 256]
    # Each label class has vanishing nonconstant moments through order two.
    masks = [sum(1 << j for j in s) for r in range(3)
             for s in combinations(range(12), r)]
    for a in range(16):
        assert not np.any(fwht((label == a).astype(np.int64))[masks[1:]])
    # Test all products of local characters of total degree at most two.
    fu, fv, fw, fd = [fwht(s.astype(np.int64)) for s in (u, v, w, good)]
    for i in masks:
        for j in masks:
            if i.bit_count()+j.bit_count() <= 2:
                plus = int(fu[i])*int(fv[j])-int(fd[i ^ j])
                minus = int(fu[i])*int(fw[j])
                assert minus-plus == (256 if i == j else 0)
    square = int(fu[0])*int(fw[0])
    assert square == 1048576 and square == d*int(fd[0])
    print("synthetic quarter", square, "vs", square-int(fd[0]),
          "difference as fraction of full rectangle 1/4096")


def fixed_witness():
    cases = json.loads(Path(__file__).with_name("diagonal.json").read_bytes())
    case, = [x for x in cases if x["n"] == 268904 and x["t"] == 3]
    masks = [sum(1 << j for j in s) for r in range(1, 4)
             for s in combinations(range(16), r)]
    coeff = case["separator"]
    assert len(coeff) == len(masks) and all(type(x) is int for x in coeff)
    assert sum(map(abs, coeff)) < 2**62
    raw = np.zeros(1 << 16, dtype=np.int64)
    raw[masks] = coeff
    values = fwht(raw)
    assert sum(map(int, values)) == 0 and min(abs(values)) > 0
    assert values[0] > 0 and (values < 0).sum() == 31597
    return values


def real_tests():
    f = fixed_witness()
    p = 2*np.arange(len(f))+1
    sieve = np.frombuffer(table(268907), dtype=np.uint8)
    for n, total, answer, top, sample, firstgap in [
            (268902, 233747, 1233, 2662, [[238,264],[385,415]], 2870),
            (268904, 209324, 0, 1306, [[176,242],[280,385]], 0),
            (268906, 234326, 805, 1595, [[240,242],[385,384]], 1010)]:
        u, v = sieve[p].astype(bool), sieve[n-p].astype(bool)
        a, b = u & (f < 0), v & (f < 0)
        two = panels(a, b, 512, 2).tolist()
        three = panels(a, b, 512, 3).tolist()
        assert two[0] == sample and defect(two[0]) == firstgap
        assert min(x for c in two for row in c for x in row) > 0
        d = [defect(c) for c in two]
        out = [recover(c) for c in three]
        assert all(x is not None for x in out)
        assert len(out) == len(d) == 128
        assert all((x > 0) == (sum(y) > 0) for x, y in zip(d, out))
        assert sum(x > 0 for x in d) == (128 if answer else 0)
        assert sum(map(sum, out)) == answer
        for panels_k in (two, three):
            assert sum(x for c in panels_k for row in c for x in row) == total
        # First direct check of the hidden diagonal.
        center = u & v
        assert int(center.sum()) == top
        if n == 268904:
            assert min(f[center]) == 9
        truth = (center & (f < 0)).reshape(-1, 512)
        colors = np.arange(512)*3//512
        assert out == np.stack([truth[:, colors == i].sum(1)
                                for i in range(3)], axis=1).tolist()
        print(n, "off-center", total, "positive gaps", sum(x > 0 for x in d),
              "reconstructed negative hits", answer, "all pairs", top)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exact_small()
    collision()
    precision_example()
    real_tests()
