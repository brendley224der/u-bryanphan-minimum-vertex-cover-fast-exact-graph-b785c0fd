"""Minimum vertex cover size, exact, for batches of graphs (N <= 40).

Reads the batch from the only file in /input and writes one answer per
graph to /output/<id>.out. Pure standard library.

Method: minimum vertex cover = N - (maximum independent set size).
Each graph is reduced first (isolated vertices and leaves are taken into
the independent set, degree-2 vertices are folded or taken when their
neighbours are adjacent), then split into connected components.
Sparse components are finished by branch-and-reduce with folding;
the rest by a bitmask maximum-clique branch and bound on the complement
graph (greedy colouring bound, vertices ordered by degree), seeded by
greedy independent sets. All arithmetic on vertex sets is
done with Python integers as bitmasks.
"""
from os import listdir

def alpha_br(adj_in, alive, n):
    # branch-and-reduce MIS on alive subset; adj_in not mutated
    def search(adj, alive):
        taken=0
        stack=[]
        T=alive
        while T:
            b=T&-T;v=b.bit_length()-1;T^=b
            if (adj[v]&alive).bit_count()<=2:stack.append(v)
        while stack:
            v=stack.pop()
            if not alive>>v&1:continue
            nb=adj[v]&alive;d=nb.bit_count()
            if d==0:
                taken+=1;alive&=~(1<<v);removed=1<<v
            elif d==1:
                taken+=1;removed=(1<<v)|nb;alive&=~removed
            elif d==2:
                a=(nb&-nb).bit_length()-1;b=(nb^(1<<a)).bit_length()-1
                if adj[a]>>b&1:
                    taken+=1;removed=(1<<v)|nb;alive&=~removed
                else:
                    F=((adj[a]|adj[b])&alive)&~((1<<v)|(1<<a)|(1<<b))
                    taken+=1;alive&=~((1<<a)|(1<<b));adj[v]=F
                    T=F
                    while T:
                        bit=T&-T;w=bit.bit_length()-1;T^=bit
                        adj[w]=(adj[w]&~((1<<a)|(1<<b)))|(1<<v);stack.append(w)
                    stack.append(v);continue
            else:continue
            R=removed
            while R:
                bit=R&-R;x=bit.bit_length()-1;R^=bit
                T=adj[x]&alive
                while T:
                    bit2=T&-T;w=bit2.bit_length()-1;T^=bit2
                    if (adj[w]&alive).bit_count()<=2:stack.append(w)
        if not alive:return taken
        seed=alive&-alive;comp=seed;front=seed
        while front:
            nb=0;T=front
            while T:
                bit=T&-T;nb|=adj[bit.bit_length()-1];T^=bit
            front=nb&alive&~comp;comp|=front
        if comp!=alive:
            return taken+search(adj,comp)+search(adj,alive&~comp)
        bv=-1;bd=-1;T=alive
        while T:
            b=T&-T;v=b.bit_length()-1;T^=b;d=(adj[v]&alive).bit_count()
            if d>bd:bd=d;bv=v
        v=bv
        a=1+search(list(adj),alive&~((1<<v)|adj[v]))
        b=search(adj,alive&~(1<<v))
        return taken+(a if a>b else b)
    return search(list(adj_in),alive)


def alpha_component(comp, adj, n):
    # vertices of comp, order by degree within comp ascending
    verts=[];degs=[]
    C=comp
    while C:
        b=C&-C;v=b.bit_length()-1;C^=b
        verts.append(v);degs.append((adj[v]&comp).bit_count())
    k=len(verts)
    if k==1:
        return 1
    total_deg=sum(degs)
    if k>12 and total_deg*5<k*18:
        return alpha_br(adj,comp,n)
    full=(1<<k)-1
    if comp==full and total_deg>=12*k:
        # Dense: relabelling by degree costs more (2m bit steps) than the
        # search it saves. Keep original labels; degree order is used
        # only for the greedy heuristics.
        G=adj
        order=sorted(range(k),key=degs.__getitem__)
    else:
        order_idx=sorted(range(k),key=degs.__getitem__)
        verts=[verts[i] for i in order_idx]
        order=list(range(k))
        if comp==full and verts==order:
            G=adj
        else:
            pos=[-1]*n
            for i,v in enumerate(verts):pos[v]=i
            G=[0]*k
            for i,v in enumerate(verts):
                m=0;a=adj[v]&comp
                while a:
                    b=a&-a;a^=b;m|=1<<pos[b.bit_length()-1]
                G[i]=m
    H=[full^(1<<i)^G[i] for i in range(k)]
    best=0
    # root coloring
    def color_code(P):
        coded=[];app=coded.append;color=0;R=P
        while R:
            color+=1;Q=R
            while Q:
                b=Q&-Q;v=b.bit_length()-1;app(v|(color<<6));R&=~b;Q&=G[v]
        return coded
    root=color_code(full)
    bound=root[-1]>>6 if root else 0
    # greedy heuristics: degree order and reverse
    for seq in (order,order[::-1]):
        P=full;c=0
        for v in seq:
            if P>>v&1:
                c+=1;P&=H[v]
                if not P:break
        if c>best:best=c
    if best>=bound:
        return best
    def expand(size,P,coded=None):
        nonlocal best
        if coded is None:
            coded=[];app=coded.append;color=0;R=P
            while R:
                color+=1;Q=R
                while Q:
                    b=Q&-Q;v=b.bit_length()-1;app(v|(color<<6));R&=~b;Q&=G[v]
        remaining=P
        for x in reversed(coded):
            if size+(x>>6)<=best:
                return
            v=x&63;remaining&=~(1<<v);newP=remaining&H[v]
            if newP:
                expand(size+1,newP)
            elif size+1>best:
                best=size+1
    expand(0,full,root)
    return best

def alpha_graph(n,adj_in):
    if n==0:
        return 0
    adj=list(adj_in)
    alive=(1<<n)-1
    taken=0
    # reductions if any degree <=2
    stack=[v for v in range(n) if adj[v].bit_count()<=2]
    if stack:
        while stack:
            v=stack.pop()
            if not (alive>>v&1):
                continue
            nb=adj[v]&alive
            d=nb.bit_count()
            if d==0:
                taken+=1;alive&=~(1<<v);removed=(1<<v)
            elif d==1:
                taken+=1;removed=(1<<v)|nb;alive&=~removed
            elif d==2:
                a=(nb&-nb).bit_length()-1
                b=(nb^(1<<a)).bit_length()-1
                if adj[a]>>b&1:
                    taken+=1;removed=(1<<v)|nb;alive&=~removed
                else:
                    # fold v,a,b -> f at v
                    F=((adj[a]|adj[b])&alive)&~((1<<v)|(1<<a)|(1<<b))
                    taken+=1
                    alive&=~((1<<a)|(1<<b))
                    adj[v]=F
                    T=F
                    while T:
                        bit=T&-T;w=bit.bit_length()-1;T^=bit
                        adj[w]=(adj[w]&~((1<<a)|(1<<b)))|(1<<v)
                        stack.append(w)
                    stack.append(v)
                    continue
            else:
                continue
            # push neighbors of removed vertices
            R=removed
            while R:
                bit=R&-R;x=bit.bit_length()-1;R^=bit
                T=adj[x]&alive
                while T:
                    bit2=T&-T;w=bit2.bit_length()-1;T^=bit2
                    if (adj[w]&alive).bit_count()<=2:
                        stack.append(w)
    total=taken
    remaining=alive
    while remaining:
        seed=remaining&-remaining
        comp=seed;front=seed
        while front:
            nb=0;T=front
            while T:
                bit=T&-T;nb|=adj[bit.bit_length()-1];T^=bit
            front=nb&remaining&~comp
            comp|=front
        remaining&=~comp
        total+=alpha_component(comp,adj,n)
    return total

def solve_graph(n,adj):
    return n-alpha_graph(n,adj)

def main():
    try:
        names = listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = list(map(int, f.read().split()))
        out_path = "/output/" + (name[:-3] if name.endswith(".in") else name) + ".out"
    else:
        import sys
        data = list(map(int, sys.stdin.buffer.read().split()))
        out_path = None
    answers = []
    if data:
        i = 1
        for _ in range(data[0]):
            n = data[i]
            m = data[i + 1]
            i += 2
            adj = [0] * n
            for _ in range(m):
                u = data[i]
                v = data[i + 1]
                i += 2
                adj[u] |= 1 << v
                adj[v] |= 1 << u
            answers.append(str(n - alpha_graph(n, adj)))
    text = "\n".join(answers)
    if text:
        text += "\n"
    if out_path is None:
        import sys
        sys.stdout.write(text)
    else:
        with open(out_path, "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
