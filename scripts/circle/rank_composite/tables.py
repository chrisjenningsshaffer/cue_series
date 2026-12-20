"""Markdown tables from verify_*.json."""
import json, sys
fn = sys.argv[1]
ns = [int(x) for x in sys.argv[2].split(',')]
Ks = [int(x) for x in sys.argv[3].split(',')]
d = json.load(open(fn))
for key, res in d.items():
    print(f'\n**l/u = {key}**\n')
    print('| n | A(l/u;n) | ' + ' | '.join(f'K={K}' for K in Ks) + ' |')
    print('|---|---|' + '---|' * len(Ks))
    for n in ns:
        r = res.get(str(n))
        if r is None:
            continue
        A = float(r['A'])
        print(f'| {n} | {A:.10g} | ' + ' | '.join(f"{r['err'][str(K)]:.3g}" for K in Ks) + ' |')
