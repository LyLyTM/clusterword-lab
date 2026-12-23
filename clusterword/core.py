"""Clustering Lyndon words: exact small-alphabet census laboratory.

Definitions (explicit, following the standard BWT literature):
- The Burrows-Wheeler transform bw(w) of a word w lists the last letters
  of the conjugates (rotations) of w in lexicographic order.
- A primitive word w is *clustering* if every letter occurs in a single
  block of bw(w) (the blocks may appear in any order; the block order is
  called the pi-order here).
- It is *perfectly clustering* if bw(w) is weakly decreasing, i.e. the
  blocks run from the largest letter to the smallest.
- A Lyndon word is a primitive word strictly smaller than all its
  nontrivial rotations.
- The standard factorization of a Lyndon word w = u v takes v to be the
  longest proper Lyndon suffix of w (classical definition).

Only the Python standard library is used.
"""
from collections import Counter
from itertools import product
from math import gcd


def rotations(w):
    return [w[i:] + w[:i] for i in range(len(w))]


def bwt(w):
    """Burrows-Wheeler transform via sorted conjugates."""
    if not w:
        return ""
    return "".join(r[-1] for r in sorted(rotations(w)))


def bwt_inverse(b):
    """Invert the BWT of a primitive word (LF-mapping)."""
    n = len(b)
    if n == 0:
        return ""
    # LF[i] = position in the sorted-first-column order of the row whose
    # last letter is b[i]; standard occurrence-rank construction.
    order = sorted(range(n), key=lambda i: b[i])
    lf = [0] * n
    for rank, i in enumerate(order):
        lf[i] = rank
    # Walk the cycle starting at row 0 (the original word is the rotation
    # whose last letter precedes its first; recover letters backwards).
    row = 0
    out = []
    for _ in range(n):
        out.append(b[row])
        row = lf[row]
    return "".join(reversed(out))


def is_primitive(w):
    n = len(w)
    return all(n % d or w[:d] * (n // d) != w for d in range(1, n))


def is_lyndon(w):
    return bool(w) and is_primitive(w) and all(
        w < w[i:] + w[:i] for i in range(1, len(w))
    )


def is_lyndon_suffix(w):
    """Oracle: Lyndon iff strictly smaller than every proper suffix."""
    return bool(w) and all(w < w[i:] for i in range(1, len(w)))


def runs(word):
    return sum(1 for i, c in enumerate(word) if i == 0 or c != word[i - 1])


def block_order(w):
    """Order in which letter blocks appear in bw(w)."""
    return "".join(dict.fromkeys(bwt(w)))


def is_clustering(w):
    if not w or not is_primitive(w):
        return False
    b = bwt(w)
    return runs(b) == len(set(b))


def is_perfectly_clustering(w):
    if not w or not is_primitive(w):
        return False
    b = bwt(w)
    return list(b) == sorted(b, reverse=True)


def is_clustering_lyndon(w):
    return is_lyndon(w) and is_clustering(w)


def parikh(w, alphabet):
    return tuple(w.count(c) for c in alphabet)


def census(sigma, n):
    """All words of length n over the first sigma letters, classified."""
    alphabet = "abcd"[:sigma]
    words = ["".join(p) for p in product(alphabet, repeat=n)]
    lyndon = [w for w in words if is_lyndon(w)]
    clustering_lyndon = [w for w in lyndon if is_clustering(w)]
    perfect_lyndon = [w for w in lyndon if is_perfectly_clustering(w)]
    return {
        "alphabet": alphabet,
        "words": words,
        "lyndon": lyndon,
        "clustering_lyndon": clustering_lyndon,
        "perfect_lyndon": perfect_lyndon,
    }


def clustering_splits(w):
    """All split positions i with both factors clustering Lyndon."""
    return [
        i
        for i in range(1, len(w))
        if is_clustering_lyndon(w[:i]) and is_clustering_lyndon(w[i:])
    ]


def standard_factorization(w):
    """w = u v with v the longest proper Lyndon suffix (w Lyndon, |w|>1)."""
    i = min(i for i in range(1, len(w)) if is_lyndon(w[i:]))
    return w[:i], w[i:]


SELECTORS = {
    "longest_lyndon_suffix": lambda w: min(
        i for i in range(1, len(w)) if is_lyndon(w[i:])
    ),
    "shortest_lyndon_suffix": lambda w: max(
        i for i in range(1, len(w)) if is_lyndon(w[i:])
    ),
    "longest_lyndon_prefix": lambda w: max(
        i for i in range(1, len(w)) if is_lyndon(w[:i])
    ),
    "shortest_lyndon_prefix": lambda w: min(
        i for i in range(1, len(w)) if is_lyndon(w[:i])
    ),
}


def selector_success(words, name):
    sel = SELECTORS[name]
    return sum(
        1
        for w in words
        if is_clustering_lyndon(w[: sel(w)])
        and is_clustering_lyndon(w[sel(w):])
    )


def factorization_depth(w):
    if len(w) == 1:
        return 0
    u, v = standard_factorization(w)
    return 1 + max(factorization_depth(u), factorization_depth(v))


def is_product_of_two_palindromes(w):
    return any(
        w[:i] == w[:i][::-1] and w[i:] == w[i:][::-1]
        for i in range(1, len(w))
    )


def duval_factorization(w):
    """Chen-Fox-Lyndon factorization by Duval's algorithm."""
    factors = []
    i, n = 0, len(w)
    while i < n:
        j, k = i + 1, i
        while j < n and w[k] <= w[j]:
            if w[k] < w[j]:
                k = i
            else:
                k += 1
            j += 1
        while i <= k:
            factors.append(w[i:i + (j - k)])
            i += j - k
    return factors


def mobius_phi_count(n):
    """Euler totient, for the binary (Christoffel) count check."""
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def pi_order_distribution(words):
    return Counter(block_order(w) for w in words)


def product_converse(pool):
    """Pairs (u, v) of clustering Lyndon words: is u v clustering Lyndon?"""
    stats = Counter()
    examples = {}
    for u in pool:
        for v in pool:
            w = u + v
            key = (u < v, is_lyndon(w),
                   is_clustering(w) if is_lyndon(w) else None)
            stats[key] += 1
            examples.setdefault(key, (u, v, w, bwt(w)))
    return stats, examples
