"""Exhaustive search for KMR product identities.

usage:  search_all.py TAG MODE A B [--B=6] [--H=2] [--procs=10]
  MODE = all  : every K in [A, B]
  MODE = 24P  : K = 24P for P in [A, B]
For each K, every class b (gcd(b,K)=1) and every even sign pattern mod H*h is
searched with engine.search_class (exact pruning at |e_n| > B).
Writes search_TAG.jsonl (one line per K) and search_TAG.out (summary).
"""
import json
import sys
import time
from multiprocessing import Pool

from engine import coprime_classes, ntheta, search_class, period_U, units_sqrt1

ARGS = {}


def run_K(K):
    B = ARGS['B']
    Hm = ARGS['H']
    t0 = time.time()
    st = {}
    hits = []
    unres = []
    bs = coprime_classes(K)
    if not ARGS.get('allb'):
        bs = [1]  # transfer theorem: the hit types do not depend on the class b
    nth = ntheta(K)
    if nth == 1 and Hm == 2 and not ARGS.get('all1'):
        # one theta product: both patterns are Jacobi triple products (proved)
        return dict(K=K, ntheta=1, h=period_U(K), U=len(units_sqrt1(K)),
                    nclasses=len(bs), time=round(time.time() - t0, 3), nodes=0,
                    leaves_possible=2 * len(bs), hits=[], unresolved=[],
                    skipped_jtp=True)
    for b in bs:
        r = search_class(K, b, B=B, Hmult=Hm, stats=st)
        free = sorted(r['hits'][0][0]) if r['hits'] else None
        for pat, Lp, ee in r['hits']:
            keys = sorted(pat)
            bits = ''.join('+' if pat[k] > 0 else '-' for k in keys)
            nzr = [(i + 1, x) for i, x in enumerate(ee) if x] if nth >= 3 else []
            hits.append([b, bits, Lp, max(abs(x) for x in ee) if ee else 0, nzr])
        for pat in r['unresolved']:
            keys = sorted(pat)
            unres.append([b, ''.join('+' if pat[k] > 0 else '-' for k in keys)])
    return dict(K=K, ntheta=ntheta(K), h=period_U(K), U=len(units_sqrt1(K)),
                nclasses=len(bs), time=round(time.time() - t0, 3),
                nodes=st.get('nodes', 0), leaves_possible=st.get('leaves_possible', 0),
                hits=hits, unresolved=unres)


def init(a):
    ARGS.update(a)


def main():
    tag, mode, A, Bv = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    opts = dict(B=6, H=2, procs=10, all1=0, allb=0)
    for x in sys.argv[5:]:
        k, v = x.lstrip('-').split('=')
        opts[k] = int(v)
    if mode == 'all':
        Ks = list(range(A, Bv + 1))
    elif mode == '24P':
        Ks = [24 * P for P in range(A, Bv + 1)]
    else:
        raise SystemExit(mode)
    # big K first for load balance
    Ks.sort(reverse=True)
    t0 = time.time()
    res = []
    with Pool(opts['procs'], initializer=init, initargs=(opts,)) as pool:
        with open(f'search_{tag}.jsonl', 'w') as fh:
            for r in pool.imap_unordered(run_K, Ks, chunksize=1):
                fh.write(json.dumps(r) + '\n')
                fh.flush()
                res.append(r)
    res.sort(key=lambda r: r['K'])
    tot = time.time() - t0
    with open(f'search_{tag}.out', 'w') as out:
        out.write(f"# search {tag}: mode={mode} range=[{A},{Bv}] B={opts['B']} "
                  f"H={opts['H']}h  wall={tot:.0f}s  cpu={sum(r['time'] for r in res):.0f}s\n")
        out.write(f"# K values: {len(res)}; classes: {sum(r['nclasses'] for r in res)}; "
                  f"patterns (2^(free-1) summed): {sum(r['leaves_possible'] for r in res)}; "
                  f"DFS nodes: {sum(r['nodes'] for r in res)}\n")
        from collections import Counter
        c = Counter()
        cu = 0
        njtp = 0
        for r in res:
            c[r['ntheta']] += len(r['hits'])
            cu += len(r['unresolved'])
            if r.get('skipped_jtp'):
                njtp += r['nclasses']
        out.write(f"# ntheta=1 classes not searched (both patterns are single JTP products): {njtp}\n")
        out.write(f"# hits by ntheta: {dict(sorted(c.items()))}; unresolved leaves: {cu}\n")
        out.write("# hits with ntheta >= 3 (K b signs period max|e|):\n")
        for r in res:
            if r['ntheta'] >= 3:
                for h in r['hits']:
                    out.write(f"K={r['K']} b={h[0]} signs={h[1]} L={h[2]} max|e|={h[3]}\n")
            for u in r['unresolved']:
                out.write(f"UNRESOLVED K={r['K']} b={u[0]} signs={u[1]}\n")
    print(open(f'search_{tag}.out').read()[:3000])


if __name__ == '__main__':
    main()
