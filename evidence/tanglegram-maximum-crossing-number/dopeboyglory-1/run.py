"""Exact 65536-leaf tanglegram. Python 3.12, integers only."""
import json
from math import isqrt

H = 16
N = 1 << H


def block(k):
    m, n = 1 << k, 1 << (H-1-k)
    if k <= 3:
        masks = [(j << 1) % (1 << m) for j in range(n)]
        assert n % (1 << (m-1)) == 0
        signs = 0
        best = sum(abs(m-2*z.bit_count()) for z in masks)
    elif k == 4:
        labels = [0,1,2,4,8,16,32,64,128,256,512,1024,426,965,343,699]
        masks = [sum(((a & j).bit_count() % 2) << i
                     for i,a in enumerate(labels)) for j in range(n)]
        dim = n.bit_length()-1
        assert labels[:dim+1] == [0]+[1 << i for i in range(dim)]
        best, signs = max((sum(abs(16-2*(z ^ x).bit_count()) for z in masks), x)
                          for x in range(0, 65536, 1 << (dim+1)))
    elif k == 5:
        W = [sum(((i & j).bit_count()%2) << i for i in range(16))
             for j in range(16)]
        def mag(x,j):
            return abs(16-2*(x ^ W[j]).bit_count())
        top = [0]*17
        arg = [0]*17
        for x in range(32768):
            acc = 0
            for a,v in enumerate(sorted((mag(x,j) for j in range(16)),
                                        reverse=True),1):
                acc += v
                if acc > top[a]:
                    top[a],arg[a] = acc,x
        bound,a = max((top[a]+top[16-a],a) for a in range(17))
        x,y = arg[a],arg[16-a]
        signs = x | y << 16
        p = sorted(range(16),key=lambda j: -mag(x,j))
        q = sorted(range(16),key=lambda j: mag(y,j))
        masks = [W[i] | ((W[j]^t) << 16)
                 for i,j in zip(p,q) for t in (0,65535)] * (n//32)
        best = 2*bound*(n//32)
    else:
        masks = [sum(((i & j & 63).bit_count() % 2) << i
                     for i in range(m)) for j in range(n)]
        signs = sum((((i & (i >> 1) & 21).bit_count()) % 2) << i
                    for i in range(m))
        best = m*n // isqrt(64)
    dots = [m-2*(z ^ signs).bit_count() for z in masks]
    assert sum(map(abs,dots)) == best
    return masks, [(signs >> i)&1 for i in range(m)], [int(d<0) for d in dots], best


def newick(a,b):
    if b-a == 1:
        return str(a)
    c = (a+b)//2
    return '('+newick(a,c)+','+newick(c,b)+')'


def rank(x, flips):
    r = 0
    for d in range(H):
        u = x >> (H-d)
        r = 2*r + (((x >> (H-1-d)) & 1) ^ flips[d][u])
    return r


def inversions(seq):
    bit = [0]*(N+1)
    total = 0
    for x in reversed(seq):
        i = x
        while i:
            total += bit[i]
            i -= i & -i
        i = x+1
        while i <= N:
            bit[i] += 1
            i += i & -i
    return total


def main():
    if not __debug__:
        raise ValueError("Enable assertions")
    blocks = [block(k) for k in range(H//2)]
    flips = [b[1] for b in blocks]+[b[2] for b in reversed(blocks)]
    perm = []
    for x in range(N):
        y = 0
        for t in range(H):
            d = H-1-t
            u = x >> (H-d)
            i,j = (u,y) if d<t else (y,u)
            toggle = (blocks[min(d,t)][0][j] >> i)&1
            y = 2*y + (((x >> t)&1) ^ toggle)
        perm.append(y)
    assert sorted(perm) == list(range(N))
    scores = [b[3] for b in blocks]
    answer = N*(N-1)//4 - sum(scores)
    order = [None]*N
    for x,y in enumerate(perm):
        order[rank(x,flips)] = rank(y,flips)
    assert sorted(order) == list(range(N))
    assert inversions(order) == answer
    print(json.dumps(dict(L_and_R=newick(0,N)+';', matching=perm, scores=scores),
                     separators=(',',':')))
    print(json.dumps(dict(interval=[str(answer)]*2)))


if __name__ == '__main__':
    main()
