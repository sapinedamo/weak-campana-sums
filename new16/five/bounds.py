def root(t,d):
    l,r=0,1<<24
    while l+1<r:
        j=(l+r)//2
        if j**d<1<<t:l=j
        else:r=j
    assert (r-1)**d<1<<t<=r**d
    return r
print(root(8879,400),root(9091,400),root(9054,600))
