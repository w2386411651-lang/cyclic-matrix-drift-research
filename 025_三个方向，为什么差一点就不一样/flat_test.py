"""Integer checks for the interval constructions in Section 12.
All masses below are in units of 1/H and rho=2*t/H.
"""
import json

def assignment(r,t,v,H):
    if t>=v:
        w=[2*v]+[v]*(r-2)+[0]
        blocks=[(v,0)]+[(v,j) for j in range(1,r-1)]+[(v,0)]
        return w,blocks,"merged"
    if r==2:return [v+t,v-t],[],"two"
    m=r//2
    if r%2:
        w=[v]*r
        blocks=[(v,1)]
        for j in range(2,m+2):blocks.extend([(v,None),(v,j)])
        return w,blocks,"odd"
    w=[v+t]+[v]*(r-2)+[v-t]
    blocks=[(t,0)]
    for j in range(1,m+1):blocks.extend([(v-t,None),(v,j)])
    blocks.append(((m-1)*t,None))
    return w,blocks,"even"

def check():
    counts=dict(cases=0,intervals=0,prefixes=0,merged=0,two=0,odd=0,even=0)
    for r in range(2,21):
        v=8
        H=r*v
        for t in [1,3,6,7,8,10]:
            w,blocks,kind=assignment(r,t,v,H)
            counts["cases"]+=1
            counts[kind]+=1
            assert sum(w)==H and min(w)>=0 and len(w)==r
            if kind=="two":prefix=[[x*2*t,x*(v-t)] for x in range(H+1)]
            else:
                prefix=[[0]*r]
                for size,j in blocks:
                    for _ in range(size):
                        row=prefix[-1].copy()
                        if j is not None:row[j]+=H
                        prefix.append(row)
            W=[x*H for x in w]
            assert len(prefix)==H+1 and all(x<=y for x,y in zip(prefix[-1],W))
            loss=H*H-sum(prefix[-1])
            # Four times the cost times H^3 compared to four times F2 times H^3.
            cost=8*t*loss+2*H*(sum(x*x for x in w)-r*v*v)
            assert 0<=cost<=H*(H*H-max(H-2*t,0)**2)
            for a in range(H+1):
                for b in range(a,H+1):
                    counts["intervals"]+=1
                    left=[w0-x+y for w0,x,y in zip(W,prefix[b],prefix[a])]
                    assert min(left)>=0 and left[0]==max(left)
                    mass=(H-b+a)*H
                    s=0
                    for j,z in enumerate(sorted(left,reverse=True),1):
                        s+=z
                        assert s>=min(j*v*H,mass),(r,t,a,b,j)
                    counts["prefixes"]+=r
    return dict(status="pass",counts=counts)
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable assertions")
    print(json.dumps(check(),indent=2))
