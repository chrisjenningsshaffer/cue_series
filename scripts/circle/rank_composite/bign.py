"""Spot checks of the exact formula at large n (n = 1000, 2000), K <= 1000."""
import sys
sys.path.insert(0, '.')
from multiprocessing import Pool
from verify import run
def main():
    tasks = [(l, u, 1000, [1000, 2000]) for (l, u) in [(1, 8), (3, 8), (1, 9), (4, 9), (1, 10), (3, 10), (1, 12), (5, 12), (1, 14), (1, 16), (1, 15)]]
    with Pool(10) as p:
        out = p.map(run, tasks, chunksize=1)
    print('| l/u | n | A(l/u;n) | S_1 - A | S_10 - A | S_100 - A | S_1000 - A |')
    print('|---|---|---|---|---|---|---|')
    for l, u, res in out:
        for n, r in res.items():
            e = r['err']
            print(f"| {l}/{u} | {n} | {r['A']} | {e[1]:.3g} | {e[10]:.3g} | {e[100]:.3g} | {e[1000]:.3g} |")


if __name__ == '__main__':
    main()
