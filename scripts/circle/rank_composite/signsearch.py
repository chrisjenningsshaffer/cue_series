import sys, math, itertools
sys.path.insert(0,'.')
from bringmann_sun import sun_kterm
from rc import kterm
n=37
data={'B':[], 'D':[]}
for u in range(2,25,2):
    for l in range(1,u):
        if math.gcd(l,u)!=1: continue
        for k in range(1,121):
            a,b=kterm(l,u,n,k); s=sun_kterm(l,u,n,k)
            if abs(s)<1e-9 and abs(a)<1e-9: continue
            sc=max(1,abs(s))
            if abs(a-s.real)<1e-8*sc: r=0
            elif abs(a+s.real)<1e-8*sc: r=1
            else:
                print('non-sign mismatch',l,u,k,a,s); continue
            g=math.gcd(k,u); k1=k//g; c1=u//g
            F=(k*l)//u; br=(k1*l)%c1
            feats=dict(k=k,k1=k1,g=g,c1=c1,F=F,br=br,l=l,kl=k*l,k1l=k1*l,ub2=u//2, kF=k*F, k1F=k1*F, Fl=F*l, c1h=c1//2 if c1%2==0 else 0, kc1=k*c1)
            data['B' if k%u==0 else 'D'].append((r,feats,(l,u,k)))
names=list(data['D'][0][1].keys())
for typ in ('B','D'):
    rows=data[typ]
    found=[]
    for size in range(0,4):
        for sub in itertools.combinations(names,size):
            if all((sum(f[x] for x in sub)%2)==r for r,f,_ in rows):
                found.append(sub)
        if found: break
    print(typ, len(rows), 'rules:', found[:10])
    if not found:
        # show some mismatch examples
        print([ (t, r) for r,f,t in rows][:40])
