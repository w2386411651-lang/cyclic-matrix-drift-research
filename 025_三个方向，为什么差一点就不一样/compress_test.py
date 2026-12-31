"""Finite incidence checks for Sections 02 and 06-07. Integers only."""
from bisect import bisect_right, bisect_left
import json

def check():
    counts=dict(partitions=0,windows=0,shifted=0,embedded_lengths=0,embedded_windows=0)
    for g in range(1,11):
        for mask in range(1<<(g-1)):
            starts=[0]+[j for j in range(1,g) if (mask>>(j-1))&1]
            b=len(starts)
            end=starts[1:]+[g]
            counts["partitions"]+=1
            # Four consecutive heavy rows, padded with empty rows at both ends.
            reps=[i*g+j for i in range(4) for j in starts]
            for left in range(1-g,4*g):
                counts["windows"]+=1
                row,col=divmod(left,g)
                first=row*b+bisect_left(starts,col)
                selected=[i for i,p in enumerate(reps) if left<=p<left+g]
                assert selected==[i for i in range(first,first+b) if 0<=i<4*b]
                uncompressed=set(range(max(left,0),min(left+g,4*g)))
                lifted=set()
                for i in selected:
                    lifted.update(range(reps[i],(i//b)*g+end[i%b]))
                diff=uncompressed^lifted
                if col in starts:
                    assert not diff
                else:
                    counts["shifted"]+=1
                    q=bisect_right(starts,col)-1
                    assert end[q]-starts[q]>1
                    assert diff and all(starts[q]<=p%g<end[q] for p in diff)
                    assert all(p//g in (row,row+1) for p in diff)
    # Dilation with negative indices as well as positive ones. Check both
    # the individual embedded points and the full cells merged on pullback.
    for g in range(1,37):
        for b in range(1,g+1):
            counts["embedded_lengths"]+=1
            def p(i):return (i*g)//b
            reps=[p(i) for i in range(-4*b,4*b+1)]
            for i in range(-3*b,3*b):
                assert p(i+b)==p(i)+g
                assert sum(p(j+1)-p(j) for j in range(i,i+b))==g
            for a in range(-3*g,3*g+1):
                counts["embedded_windows"]+=1
                assert bisect_left(reps,a+g)-bisect_left(reps,a)==b
    return dict(status='pass',counts=counts)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(check(),indent=2))
