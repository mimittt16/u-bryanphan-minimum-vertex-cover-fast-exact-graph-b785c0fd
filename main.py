# Exact minimum vertex cover, bitmask branch and bound (revised after
# timing the practice test: leaf reduction + matching bound prune well).
# Reductions: isolated vertices drop, a leaf forces its neighbour in.
# Branch on a max-degree vertex v: take v, or take all of N(v).
# Lower bound: greedy maximal matching. Upper bound: greedy cover.
import os,sys
sys.setrecursionlimit(10000)

def solve_one(n,adj):
    full=(1<<n)-1
    # greedy upper bound
    alive=full;ub=0
    while True:
        best=-1;bd=0;m=alive
        while m:
            l=m&-m;v=l.bit_length()-1;m^=l
            d=(adj[v]&alive).bit_count()
            if d>bd:bd=d;best=v
        if bd==0:break
        ub+=1;alive&=~(1<<best)
    best=[ub]
    def matching_lb(alive):
        used=0;cnt=0;m=alive
        while m:
            l=m&-m;v=l.bit_length()-1;m^=l
            if used>>v&1:continue
            nb=adj[v]&alive&~used
            if nb:
                u=(nb&-nb).bit_length()-1
                used|=(1<<v)|(1<<u);cnt+=1
        return cnt
    def rec(alive,taken):
        # reductions
        while True:
            if taken>=best[0]:return
            m=alive;leaf_nb=-1;dead=0
            while m:
                l=m&-m;v=l.bit_length()-1;m^=l
                nb=adj[v]&alive;d=nb.bit_count()
                if d==0:dead|=l
                elif d==1:leaf_nb=(nb&-nb).bit_length()-1;break
            if dead:alive&=~dead;continue
            if leaf_nb>=0:
                taken+=1;alive&=~(1<<leaf_nb);continue
            break
        if not alive:
            if taken<best[0]:best[0]=taken
            return
        if taken+matching_lb(alive)>=best[0]:return
        # max degree vertex
        bv=-1;bd=-1;m=alive
        while m:
            l=m&-m;v=l.bit_length()-1;m^=l
            d=(adj[v]&alive).bit_count()
            if d>bd:bd=d;bv=v
        nb=adj[bv]&alive
        # branch 1: take bv
        rec(alive&~(1<<bv),taken+1)
        # branch 2: take all neighbours (bv then isolated)
        rec(alive&~nb&~(1<<bv),taken+bd)
    rec(full,0)
    return best[0]

def main():
    inp=os.listdir('/input')[0]
    data=open('/input/'+inp,'rb').read().split()
    it=iter(data);out=[]
    try:t=int(next(it))
    except StopIteration:t=0
    for _ in range(t):
        n=int(next(it));m=int(next(it));adj=[0]*n
        for _ in range(m):
            u=int(next(it));v=int(next(it))
            adj[u]|=1<<v;adj[v]|=1<<u
        # split components
        seen=0;total=0
        for s in range(n):
            if seen>>s&1 or adj[s]==0:
                seen|=1<<s;continue
            comp=[];stack=[s];seen|=1<<s
            while stack:
                v=stack.pop();comp.append(v);nb=adj[v]&~seen
                while nb:
                    l=nb&-nb;u=l.bit_length()-1;nb^=l;seen|=l;stack.append(u)
            idx={v:i for i,v in enumerate(comp)}
            sub=[0]*len(comp)
            for v in comp:
                mm=adj[v];a=0
                while mm:
                    l=mm&-mm;u=l.bit_length()-1;mm^=l;a|=1<<idx[u]
                sub[idx[v]]=a
            total+=solve_one(len(comp),sub)
        out.append(str(total))
    os.makedirs('/output',exist_ok=True)
    open('/output/'+inp[:-2]+'out','w').write('\n'.join(out)+'\n')
main()

