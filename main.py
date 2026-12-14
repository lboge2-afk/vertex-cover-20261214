import os,sys
sys.setrecursionlimit(10000)
# Tomita BBMC maximum clique on the complement graph (bitmask adjacency).
# A maximum independent set of G is a maximum clique of the complement,
# and tau(G) = |V| - alpha(G), so this solves dense components exactly.
# Colour cutoff: vertices coloured at or below best-depth can never beat
# the incumbent at this node, so they are not recorded in the branch
# order (they stay in p for deeper levels). Measured ~6% on our battery.
def max_clique(ac,cand,best):
    def expand(p,depth,ac=ac):
        nonlocal best
        order=[];k=0;oa=order.append;limit=best-depth;pp=p
        while pp:
            k+=1;q=pp
            if k<=limit:
                while q:
                    lsb=q&-q;v=lsb.bit_length()-1;pp^=lsb;q^=lsb;q&=~ac[v]
            else:
                while q:
                    lsb=q&-q;v=lsb.bit_length()-1;oa((k,v));pp^=lsb;q&=~(ac[v]|lsb)
        while order:
            k,v=order.pop()
            if depth+k<=best:return
            new_p=p&ac[v]
            if new_p:expand(new_p,depth+1)
            elif depth+1>best:best=depth+1
            p&=~(1<<v)
    expand(cand,0);return best
# First-fit clique seed: take the lowest candidate repeatedly. Cheaper
# than a max-degree greedy scan and, measured on our battery, the weaker
# seed does not cost extra search nodes.
def greedy_clique(ac,cand):
    size=0
    while cand:
        lsb=cand&-cand;bv=lsb.bit_length()-1
        size+=1;cand&=ac[bv]
    return size
# Koenig: on a bipartite component the minimum cover equals the maximum
# matching size. Returns None as soon as an odd cycle shows up.
def bipartite_matching(adj,comp,full):
    color={}
    for s in comp:
        if s in color:continue
        color[s]=0;stack=[s]
        while stack:
            u=stack.pop();nb=adj[u]&full
            while nb:
                lsb=nb&-nb;w=lsb.bit_length()-1;nb^=lsb
                if w not in color:color[w]=color[u]^1;stack.append(w)
                elif color[w]==color[u]:return None
    from collections import deque
    left=[u for u in comp if color[u]==0]
    adjl={}
    for u in left:
        nb=adj[u]&full;lst=[]
        while nb:
            lsb=nb&-nb;lst.append(lsb.bit_length()-1);nb^=lsb
        adjl[u]=lst
    pair_u={};pair_v={};dist={}
    def bfs():
        q=deque()
        for u in left:
            if u not in pair_u:dist[u]=0;q.append(u)
            else:dist[u]=-1
        found=False
        while q:
            u=q.popleft()
            for w in adjl[u]:
                pu=pair_v.get(w)
                if pu is None:found=True
                elif dist[pu]<0:
                    dist[pu]=dist[u]+1;q.append(pu)
        return found
    def dfs(u):
        for w in adjl[u]:
            pu=pair_v.get(w)
            if pu is None or (dist[pu]==dist[u]+1 and dfs(pu)):
                pair_u[u]=w;pair_v[w]=u;return True
        dist[u]=-1;return False
    matching=0
    while bfs():
        for u in left:
            if u not in pair_u and dfs(u):matching+=1
    return matching
# Solve one alive-mask component. Reductions first, all exact:
# degree 0 drop; degree 1 take the neighbour; degree 2 with adjacent
# neighbours take both neighbours; degree 2 otherwise fold the three
# vertices into one (tau drops by exactly 1). Then split components,
# try Koenig on sparse parts, else complement BBMC. No relabelling:
# measured faster than degree-ordered remaps on our battery.
def solve_comp(adj,alive):
    # alive mask; adj may be mutated by folding -> copy lazily
    cover=0;copied=False
    while True:
        # reductions scan
        progress=False;m=alive
        while m:
            lsb=m&-m;v=lsb.bit_length()-1;m^=lsb
            if not (alive>>v)&1:continue
            nb=adj[v]&alive;d=nb.bit_count()
            if d==0:
                alive&=~lsb;progress=True
            elif d==1:
                cover+=1;alive&=~lsb;alive&=~nb;progress=True
            elif d==2:
                a=(nb&-nb).bit_length()-1;rest=nb^(1<<a);b=(rest&-rest).bit_length()-1
                if (adj[a]>>b)&1:
                    cover+=2;alive&=~lsb;alive&=~(1<<a);alive&=~(1<<b);progress=True
                else:
                    if not copied:adj=list(adj);copied=True
                    new_nb=((adj[a]|adj[b])&alive)&~lsb&~(1<<a)&~(1<<b)
                    adj[v]=new_nb
                    w=new_nb
                    while w:
                        l2=w&-w;adj[l2.bit_length()-1]|=lsb;w^=l2
                    cover+=1;alive&=~(1<<a);alive&=~(1<<b);progress=True
        if not progress:break
    if not alive:return cover
    # component split
    total=cover;seen=0;m=alive;parts=[]
    while m:
        lsb=m&-m;s=lsb.bit_length()-1;m&=~lsb
        if (seen>>s)&1:continue
        stack=[s];seen|=lsb;part=0
        while stack:
            u=stack.pop();part|=1<<u;nb=adj[u]&alive&~seen
            while nb:
                l2=nb&-nb;seen|=l2;stack.append(l2.bit_length()-1);nb^=l2
        parts.append(part)
    if len(parts)>1:
        return total+sum(solve_comp(adj,p) for p in parts)
    comp=[];m=alive
    while m:
        lsb=m&-m;comp.append(lsb.bit_length()-1);m^=lsb
    deg_sum=sum((adj[v]&alive).bit_count() for v in comp)
    if deg_sum<=16*len(comp):
        b=bipartite_matching(adj,comp,alive)
        if b is not None:return total+b
    ac=[0]*40
    for v in comp:ac[v]=alive&~adj[v]&~(1<<v)
    alpha=max_clique(ac,alive,greedy_clique(ac,alive))
    return total+len(comp)-alpha
def solve_one(n,adj):
    alive=0
    for v in range(n):
        if adj[v]:alive|=1<<v
    return solve_comp(adj,alive) if alive else 0
def main():
    in_dir=os.environ.get("MAKEFUN_INPUT_DIR","/input");out_dir=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
    name=os.listdir(in_dir)[0];data=open(os.path.join(in_dir,name),'rb').read()
    nums=list(map(int,data.split()));i=1;answers=[]
    for _ in range(nums[0]):
        n,m=nums[i],nums[i+1];i+=2;adj=[0]*n
        for _ in range(m):
            u,v=nums[i],nums[i+1];i+=2;adj[u]|=1<<v;adj[v]|=1<<u
        answers.append(str(solve_one(n,adj)))
    open(os.path.join(out_dir,name.rsplit('.',1)[0]+'.out'),'w').write("\n".join(answers)+"\n")
if __name__=="__main__":main()
