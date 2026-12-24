import sys
N=int(sys.argv[1]); a=[1]
for x in range(2,N+1):
    ok=True
    for j in range(len(a)):
        s=a[j]
        for m in range(j+1,len(a)):
            s+=a[m]
            if s==x: ok=False; break
            if s>x: break
        if not ok: break
    if ok: a.append(x)
print("\n".join(map(str,a)))
