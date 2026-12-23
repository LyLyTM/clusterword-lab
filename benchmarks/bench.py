"""Eight benchmark tables for clusterword-lab (fixed seeds)."""
import random
from collections import Counter
from math import gcd

from clusterword.core import (
    SELECTORS, block_order, bwt, census, clustering_splits,
    factorization_depth, is_clustering, is_clustering_lyndon, is_lyndon,
    is_perfectly_clustering, is_primitive, is_product_of_two_palindromes,
    mobius_phi_count, parikh, pi_order_distribution, product_converse,
    runs, selector_success, standard_factorization,
)


def table1_census():
    print("== 1. Census: Lyndon / clustering Lyndon / perfectly clustering ==")
    for sigma, max_n in ((2, 12), (3, 10), (4, 8)):
        for n in range(2, max_n + 1):
            c = census(sigma, n)
            extra = ""
            if sigma == 2:
                extra = f" phi(n)={mobius_phi_count(n)}"
            print(f"sigma={sigma} n={n:2d} lyndon={len(c['lyndon']):5d} "
                  f"clustering={len(c['clustering_lyndon']):4d} "
                  f"perfect={len(c['perfect_lyndon']):4d}{extra}")


def table2_selectors():
    print("\n== 2. Which split rule gives two clustering Lyndon factors? ==")
    for sigma, max_n in ((3, 10), (4, 8)):
        totals = Counter()
        grand = 0
        for n in range(2, max_n + 1):
            words = census(sigma, n)["clustering_lyndon"]
            grand += len(words)
            for name in SELECTORS:
                totals[name] += selector_success(words, name)
        for name in SELECTORS:
            print(f"sigma={sigma} {name:26s} {totals[name]}/{grand}")


def table3_split_multiplicity():
    print("\n== 3. How many clustering-Lyndon splits does a word have? ==")
    for sigma, max_n in ((2, 10), (3, 10), (4, 8)):
        dist = Counter()
        example = {}
        for n in range(2, max_n + 1):
            for w in census(sigma, n)["clustering_lyndon"]:
                k = len(clustering_splits(w))
                dist[k] += 1
                example.setdefault(k, w)
        print(f"sigma={sigma} dist={dict(sorted(dist.items()))} "
              f"examples={ {k: example[k] for k in sorted(example)} }")


def table4_pi_orders():
    print("\n== 4. Block (pi) orders of bw(w), full-alphabet words ==")
    for sigma, max_n in ((3, 10), (4, 8)):
        total = Counter()
        for n in range(sigma, max_n + 1):
            words = [w for w in census(sigma, n)["clustering_lyndon"]
                     if len(set(w)) == sigma]
            total.update(pi_order_distribution(words))
        print(f"sigma={sigma} orders={dict(sorted(total.items()))}")


def table5_product_converse():
    print("\n== 5. Converse: product of two clustering Lyndon words ==")
    for sigma, max_n in ((3, 6), (4, 5)):
        pool = [w for n in range(1, max_n + 1)
                for w in census(sigma, n)["clustering_lyndon"]]
        stats, examples = product_converse(pool)
        print(f"sigma={sigma} pool={len(pool)} stats={dict(stats)}")
        print(f"   u<v but uv not clustering example: "
              f"{examples.get((True, True, False))}")


def table6_parikh():
    print("\n== 6. Parikh vectors of ternary full-alphabet words ==")
    for n in range(3, 11):
        words = [w for w in census(3, n)["clustering_lyndon"]
                 if set(w) == set("abc")]
        counts = Counter(parikh(w, "abc") for w in words)
        print(f"n={n:2d} words={len(words):3d} vectors={len(counts):3d} "
              f"multiplicity={dict(sorted(Counter(counts.values()).items()))} "
              f"gcd>1 vectors="
              f"{sum(1 for p in counts if gcd(gcd(p[0], p[1]), p[2]) > 1)}")


def table7_palindromes_and_runs():
    print("\n== 7. Product of two palindromes vs perfectly clustering; "
          "BWT runs ==")
    for sigma, max_n in ((3, 9), (4, 8)):
        equal = True
        for n in range(2, max_n + 1):
            words = census(sigma, n)["clustering_lyndon"]
            pal = {w for w in words if is_product_of_two_palindromes(w)}
            perf = {w for w in words if is_perfectly_clustering(w)}
            equal = equal and pal == perf
        print(f"sigma={sigma} palindromic-product set == perfect set: "
              f"{equal}")
    for sigma, n in ((3, 9), (4, 8)):
        c = census(sigma, n)
        dist = Counter(runs(bwt(w)) for w in c["lyndon"])
        prim = [w for w in c["words"] if is_primitive(w)]
        clust = sum(1 for w in prim if is_clustering(w))
        print(f"sigma={sigma} n={n} Lyndon BWT-run dist="
              f"{dict(sorted(dist.items()))} primitive clustering "
              f"{clust}/{len(prim)}")


def table8_depth_and_random():
    print("\n== 8. Standard-factorization depth / split position; random ==")
    for sigma, max_n in ((3, 10), (4, 8)):
        depths = Counter()
        splits = Counter()
        total = 0
        for n in range(2, max_n + 1):
            for w in census(sigma, n)["clustering_lyndon"]:
                depths[factorization_depth(w)] += 1
                splits[len(standard_factorization(w)[0])] += 1
                total += 1
        print(f"sigma={sigma} words={total} depth="
              f"{dict(sorted(depths.items()))} left-factor length="
              f"{dict(sorted(splits.items()))}")
    rng = random.Random(20261223)
    for sigma, n in ((3, 12), (3, 20), (4, 12), (4, 20)):
        alphabet = "abcd"[:sigma]
        trials = 4000
        prim = clust = run_sum = 0
        for _ in range(trials):
            w = "".join(rng.choice(alphabet) for _ in range(n))
            if not is_primitive(w):
                continue
            prim += 1
            run_sum += runs(bwt(w))
            clust += is_clustering(w)
        print(f"random sigma={sigma} n={n} primitive={prim} "
              f"clustering={clust} mean BWT runs={run_sum / prim:.2f}")


if __name__ == "__main__":
    table1_census()
    table2_selectors()
    table3_split_multiplicity()
    table4_pi_orders()
    table5_product_converse()
    table6_parikh()
    table7_palindromes_and_runs()
    table8_depth_and_random()
