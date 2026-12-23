"""Check matching schedules including repeated vertices, all 1 <= Z <= 255."""
if not __debug__: raise RuntimeError("enable assertions")
nreq=njoin=cases=0
for Z in range(1,256):
    for w in range(0,Z//2+1):
        cases+=1
        if not w:
            nreq+=Z
            continue
        P=[];Q=[];H=[]
        for r in range(w):
            progress=list(range(r,Z,w))
            t=progress[-1]
            P.append(progress+[Z,Z+r])
            Q.append([w,t,t+w,Z+w])
            H.append([w,t,Z,t+w,Z+w])
        for v in P+Q+H:
            assert v==sorted(v) and v[-1]-v[0]==Z
        def pop(L):
            x=L.pop(0)
            return (x,L[0])
        def match(A,B):
            assert pop(A)==pop(B)
        for i in range(Z-w):
            assert pop(P[i%w])==(i,i+w)
        for r in range(w):match(H[r],Q[r])
        for r in range(w):match(H[r],P[r])
        for r in range(w):match(H[r],P[(r-Z)%w])
        for i in range(Z-w,Z):
            assert pop(Q[i%w])==(i,i+w)
        for r in range(w):match(H[r],Q[r])
        assert all(len(x)==1 for x in P+Q+H)
        nreq+=Z
        njoin+=4*w
print("cases",cases,"requested segments",nreq,"pairs",njoin,"errors",0)
