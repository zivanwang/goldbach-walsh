"""Build and verify two short Walsh summaries of cropped neighboring prime pairs.

python -B check_summaries.py
python -B check_summaries.py --summary-only

The second mode needs only the two arrays in summaries.json. In that mode
the proof is conditional on the origin of the arrays. The full mode also
rebuilds both from noncentral records and finally compares to the true center.
"""
from itertools import combinations
from pathlib import Path
import json
import sys

from check_pairs import fwht, np, table

N = 1 << 18
SIZE = 256


def indices(t):
    return np.array([sum(1 << j for j in s) for r in range(t+1)
                     for s in combinations(range(18), r)])


def records(u, v):
    """Data source. Return row and column locations, always on different words."""
    a, b = u.reshape(-1, SIZE), v.reshape(-1, SIZE)
    for k in range(1, SIZE):
        block, col = np.nonzero(a[:, :-k] & b[:, k:])
        i = SIZE*block+col
        yield i, i+k
        block, col = np.nonzero(a[:, k:] & b[:, :-k])
        j = SIZE*block+col
        yield j+k, j


def summarize(stream):
    # No primality predicates enter here. First collect statistics from records.
    colors = (np.arange(N) % SIZE)*3//SIZE
    within = np.zeros(N, dtype=np.int64)
    across = np.zeros(N, dtype=np.int64)
    counts = np.zeros(N//SIZE*9, dtype=np.int64)
    for i, j in stream:
        assert np.all(i != j) and np.all(i//SIZE == j//SIZE)
        a, b = colors[i], colors[j]
        counts += np.bincount(9*(i//SIZE)+3*a+b, minlength=len(counts))
        np.add.at(within, i[a == b], 1)
        np.add.at(across, i[(a+1) % 3 == b], 1)
    c = counts.reshape(-1, 3, 3)
    block = np.arange(N)//SIZE
    # Calibrate on the third color. The division is exact for consistent data.
    third = (colors+2) % 3
    num = c[block, third, colors]
    den = c[block, third, (colors+1) % 3]
    assert int(den.min()) > 0
    scaled, rem = np.divmod(across*num, den)
    assert not np.any(rem)
    print("observations", int(c.sum()), "panels", len(c),
          "least denominator", int(den.min()))
    masks = indices(4)
    # Transform separately. Do not subtract at individual words.
    return [fwht(x)[masks].tolist() for x in (scaled, within)]


def certify(transcript):
    # Everything here is independent of the underlying prime masks.
    masks = indices(4)
    assert len(masks) == 4048 and len(transcript) == 2
    for row in transcript:
        assert len(row) == len(masks)
        assert all(type(x) is int and abs(x) <= N*SIZE for x in row)
    spectrum = np.zeros(N, dtype=np.int64)
    spectrum[masks] = np.subtract(*transcript)
    assert spectrum[0] == 4239 and int(abs(spectrum).max()) == 4239
    m = indices(2)
    gram = spectrum[np.bitwise_xor.outer(m, m)]
    d, scale = len(m), 1 << 40
    # The floating inverse merely proposes integers. Bound all int64 operations.
    proposal = np.rint(np.linalg.inv(gram.astype(float))*scale)
    assert d == 172 and np.max(abs(proposal)) < 1 << 32
    assert d*4239*(1 << 32) + scale < 1 << 55
    r = proposal.astype(np.int64)
    residual = scale*np.eye(d, dtype=np.int64)-gram@r
    # Use Python integers in the column sums and final inequalities.
    def norm1(a):
        return max(sum(abs(int(x)) for x in col) for col in a.T)
    err, norm = norm1(residual), norm1(r)
    assert err < scale
    vec = np.zeros(N, dtype=np.int64)
    vec[m] = r[:, 0]
    poly = fwht(vec)
    gap = scale-err
    lo = int(poly.min())*gap-norm*err
    hi = int(poly.max())*gap+norm*err
    assert 1000*4239*lo > 129*scale*gap
    assert 1000*4239*hi < 2017*scale*gap
    print("summary only: two arrays of", len(masks),
          "integers, Gram dimension", d, "residual", err)
    print("4239 * weight polynomial lies strictly between 0.129 and 2.017")
    return spectrum[masks]


def generate():
    p = 2*np.arange(N)+1
    prime = np.frombuffer(table(4*N+1), dtype=np.uint8)
    u, v = prime[p].astype(bool), prime[4*N-p].astype(bool)
    u[0] = v[0] = False
    return summarize(records(u, v)), u, v


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:] not in ([], ["--summary-only"]):
        raise SystemExit("optional flag --summary-only")
    archive = json.loads(Path(__file__).with_name("summaries.json").read_bytes())
    moments = certify(archive)
    if len(sys.argv) == 1:
        actual, u, v = generate()
        assert archive == actual
        # This final independent comparison is outside the reconstruction.
        assert np.array_equal(moments, fwht((u & v).astype(np.int64))[indices(4)])
        print("all low moments match the hidden center")
