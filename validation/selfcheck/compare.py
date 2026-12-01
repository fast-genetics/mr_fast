import sys
a=open(sys.argv[1]).read().split('\n'); b=open(sys.argv[2]).read().split('\n')
mx=0; worst=''; nonnum=[]; nl=0
for x,y in zip(a,b):
    if x==y: continue
    nl+=1
    tx=x.split(' '); ty=y.split(' ')
    for i,(u,v) in enumerate(zip(tx,ty)):
        if u==v: continue
        try:
            fu=float.fromhex(u); fv=float.fromhex(v)
            r=abs(fu-fv)/max(abs(fu),abs(fv),1e-300)
            if r>mx: mx=r; worst=tx[0]+' '+' '.join(t for t in tx[1:i] if not t.startswith(('0x','-0x')))[:60]+f' {fu!r} vs {fv!r}'
        except ValueError:
            nonnum.append((x[:120],y[:120]))
print('lines differing',nl,'max relative diff %.3g'%mx); print(' worst:',worst)
for p in nonnum[:6]: print(' NONNUMERIC',p)
