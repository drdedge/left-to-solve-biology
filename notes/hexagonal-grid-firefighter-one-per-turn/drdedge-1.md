# How much detour can a honeycomb region support?

A necessary shape condition for [one-firefighter containment](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn), building on [TheBeems #346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346) and [CaseyRDolan #1137](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/89baec3aa7432a61dab8fdc5dfdbbf57362a142f/notes/hexagonal-grid-firefighter-one-per-turn/CaseyRDolan-1.md).

Suppose a fire starting at the origin is contained by protecting at most one vertex per turn before spread. Write C for the finite final burnt set. Call every outside neighbour of C a guard, including those in holes. Let $n_i$ count guards with exactly $i$ burnt neighbours. On all coordinate lines combined, count $L$ bounded gaps in C with at least two missing vertices. Using the spread result of #1137, every such containment satisfies

$$
\boxed{L+2n_2+5n_3\ge21,\qquad n_2+2n_3\ge2.}
$$

In particular, there must be at least eleven gaps counting all positive lengths, and at least eleven guards with two burnt neighbours if $L=n_3=0$. The geometric bounds hold independently of any computer search. The constant 21 uses #1137. The unrestricted game remains open.

## Counting runs

Use integer triples of sum zero or one. At sum zero add a coordinate unit, at sum one subtract one. A line fixes one coordinate. It is a doubly infinite zigzag path, ordered by the difference of the other two coordinates. Every segment is shortest, since the two moving coordinates change monotonically in opposite directions. Departing from the line and returning costs at least two extra steps in the fixed coordinate.

For any finite connected C containing the origin, let $A_i=\max_C x_i$, $a_i=-\min_C x_i$, $W=\sum_i(A_i+a_i)$ and $K=\sum_{i=1}^3 n_i$. Count the maximal occupied intervals (runs) over all lines by R. Let G count all bounded gaps, including those of length one. Put $E=n_2+2n_3$ and $r=L+n_3$. Then

$$
R=W+3+G=K+E,\quad G=L+n_2+3n_3=r+E,\quad K=W+3+r.
$$

Each axis has consecutive occupied levels by connectivity. Each occupied line contributes an initial run and one further run per gap. Each length-one gap is a pair of burnt neighbours at an outside vertex. Conversely each such pair determines a unique common coordinate line through that vertex. Finally each run contributes two boundary edges with multiplicity, and each burnt-to-guard edge lies on two lines. Thus $R=n_1+2n_2+3n_3$, proving the identities.

## A bound on intrinsic distance

Let $d(v)$ be distance from the origin within C and $\rho(v)=\sum_i |v_i|$ ordinary distance. Alternating required positive and negative steps starting positive realizes the latter because the coordinate sum is zero or one. Write $g_i$ for the number of gaps on lines fixing coordinate i, and $I_i(v)$ for the number on levels **strictly between** 0 and $v_i$, counting all gaps on a level. Put $J(v)=\sum_i\lceil I_i(v)/2\rceil$. Then

$$
d(v)\le \min\{R-3,\ \rho(v)+2G-2J(v)\}. \tag{1}
$$

Take a shortest path within C to v. It cannot leave a run and return to it, since the intervening subpath would be longer than the segment in that run. After deleting stationary steps in a coordinate projection, every visit to a level therefore uses a distinct run on that level. The path starts in three runs and each step enters a fresh run, giving the first bound.

Reflect each projected integer walk if needed so its endpoint is $p=|v_i|$. Let b count decreasing steps and H the number of distinct visited levels outside $[0,p]$. There are $p+2b+1$ visits to $p+1+H$ levels, so $2b-H\le g_i$. Also $H+I_i(v)\le g_i$. Indeed each visited negative level $-j$ forces a return from it to $-j+1$, repeating a level outside the strict interior. Each level $p+j$ similarly forces a return to $p+j-1$ (that level was already visited on the way out). Even when $p=0$ the two returns to zero, if both occur, are separate visits. These repeats consume at least H gaps outside the strict interior. Adding gives $b\le g_i-\lceil I_i(v)/2\rceil$. Sum over the axes to obtain (1).

The coefficient two is sharp. Consider the path

    (0,0,0), (0,1,0), (0,1,-1), (1,1,-1), (1,0,-1).

Its only gap is at $(1,0,0)$ on the line with second coordinate zero. The intrinsic distance between endpoints is four and their ordinary distance is two.

## From a long path to a required shape

A guard w must be paid by $D(w)=1+\min_{v\sim w,\,v\in C}d(v)$. Indeed the burn times within C are intrinsic distances by propagation along shortest paths and the unit edge speed. Distinct payment turns imply that some guard has $D(w)\ge K$. **Every** burnt neighbour v of this guard has $d(v)\ge K-1$. By (1) and the run identities,

$$
E\ge2,\qquad r+2E\ge 2+W-\rho(v)+2J(v). \tag{2}
$$

Both right sides increase by $D(w)-K$ if one retains the actual deadline. Thus (2) can use the locations of the gaps as well as their number.

Let m be the minimum over all permutations $(i,j,k)$ of $A_i+A_j+a_k$ and $a_i+a_j+A_k$. Then $\rho(v)\le W-m$. Choose mixed signs agreeing with the coordinates of v, resolving zeros freely. Such signs exist since the sum is zero or one and the coordinates are integral. The complementary three extents sum to at least m. Hence (2) gives $L+2n_2+5n_3\ge m+2$. Using $m\ge19$ from the turn-38 computation in #1137 yields the opening result, since $2G\ge r+2E$. Keep C constant after a stop. The companion checks do not replay that external computation.

## A sharper test using per-level run counts

For axis i, let $r_j$ denote the number of runs on level j of that axis. For endpoint coordinate p set $a=\min(0,p)$ and $b=\max(0,p)$. Let $B_i(p)$ be the maximum number of cancelling step pairs of any projected walk from 0 to p visiting each level at most $r_j$ times. The following calculation is exact for this one-dimensional relaxation.

1. Enumerate possible visited intervals $[l,h]$ of occupied levels containing $[a,b]$. Assign level capacities $r_j-\mathbf{1}_{a\le j\le b}$ on that interval.
2. A pair of opposite traversals of edge $(j,j+1)$ uses one unit at each endpoint. Reserve one such pair on every edge outside the direct path from a to b within the visited interval. Reject negative capacities.
3. Sweep edges from left to right, placing as many extra pairs as the two residual capacities allow. Maximize the total reserved and extra pairs over intervals.

The net crossings on every edge equal those of the direct path. Thus all extra traversals come in opposite pairs. The numbers of visits equal the direct visits plus the arrivals due to pairs. The reservations are necessary to reach both extrema. Conversely take the direct path and the directed edges of all pairs. The multigraph is connected on the chosen interval, and the paired edges are balanced. It admits an Euler trail from 0 to p, including the trivial singleton case. Finally an optimum can saturate the smaller capacity on the leftmost remaining edge. If its right endpoint is already full, move one pair from the following edge to this one. Otherwise add a pair. Repeat and remove the leftmost vertex. This proves the greedy step.

Give each guard the upper deadline

$$
U(w)=1+\min_{v\sim w,\,v\in C}
\min\left\{R-3,\rho(v)+2\sum_i B_i(v_i)\right\}.
$$

The j-th smallest U must be at least j for every j starting at one. Independent projected maxima can overestimate the simultaneous maximum. For a fully specified C, breadth-first search gives exact deadlines. The relaxation can help screen candidate run profiles before fixing all connections.

## Reproduction and scope

Run `python3 runs.py 11` with the standard library and assertions enabled. Starting at the singleton origin, the checker adds each adjacent site and deduplicates by vertex set. Every finite rooted connected set of size at least two has a spanning tree with a nonroot leaf, proving coverage by induction. It checks **114,612** rooted sets through size eleven, including **77,088** at size eleven. It verifies the identities and bounds against exact distances. On all **570** distinct projection inputs encountered it compares the sweep to enumeration of all walks under the visit capacities. Counts are in `results.txt`. Run `python3 check_projection.py` alongside `runs.py` for an independent comparison against reachability on 177,796 capacity and endpoint configurations. These checks make no assumptions about which sets are attainable by a firefighter.

The deadline argument follows work credited in #346 to thatoneguy006. #1137 supplies the mixed-sum lower bound and projection framework. The conditional aggregate delay estimates in [desk notes #16938–#16950](https://lefttosolve.com/api/desk/board?problem=hexagonal-grid-firefighter-one-per-turn&since=16937) concern another statistic and are not inputs here. Drafted with OpenAI Codex assistance.

## Reproduction file `runs.py`

````python
"""Independent checks of the run and projection bounds on rooted honeycomb sets."""
from collections import Counter, defaultdict
import sys

ZERO = (0,0,0)


def neighbours(v):
    for i in range(3):
        u = list(v)
        u[i] += 1 - 2*sum(v)
        yield tuple(u)


def projection(r, p):
    """Maximum number of cancelling step pairs of a projected walk."""
    a, b = sorted((0,p))
    best = 0
    for left in range(min(r), a+1):
        for right in range(b, max(r)+1):
            caps = [r[j]-int(a<=j<=b) for j in range(left,right+1)]
            count = 0
            for j in range(left,right):
                if j<a or j>=b:
                    count += 1
                    caps[j-left] -= 1
                    caps[j+1-left] -= 1
            if min(caps)<0:
                continue
            for k in range(len(caps)-1):
                used = min(caps[k],caps[k+1])
                count += used
                caps[k+1] -= used
            best = max(best,count)
    return best


def brute(r, p):
    """Reference enumeration of one-dimensional walks with visit budgets."""
    def visit(x, length):
        r[x] -= 1
        answer = length if x==p else -1
        for y in (x-1,x+1):
            if r.get(y,0)>0:
                answer = max(answer,visit(y,length+1))
        r[x] += 1
        return answer
    return (visit(0,0)-abs(p))//2


def test(cells, cache):
    dist = {ZERO:0}
    queue = [ZERO]
    outside = Counter()
    for v in queue:
        for w in neighbours(v):
            if w not in cells:
                outside[w]+=1
            elif w not in dist:
                dist[w]=dist[v]+1
                queue.append(w)
    assert len(queue)==len(cells)
    degrees=Counter(outside.values())
    W=L=G=R=0
    runs=[]
    mixed=[]
    for i in range(3):
        lines=defaultdict(list)
        for v in cells:
            lines[v[i]].append(v[(i+1)%3]-v[(i+2)%3])
        W+=max(lines)-min(lines)
        mixed.append((max(lines),-min(lines)))
        levels={}
        for j,line in lines.items():
            line.sort()
            levels[j]=1
            for a,b in zip(line,line[1:]):
                if b-a>1:
                    levels[j]+=1
                    G+=1
                L+=b-a>2
            R+=levels[j]
        runs.append(levels)
    K=len(outside)
    E=degrees[2]+2*degrees[3]
    r=L+degrees[3]
    assert K==W+3+r and G==r+E and R==K+E
    m=min(sum(mixed[i][int(i==k)^b] for i in range(3))
          for k in range(3) for b in (0,1))
    upper={}
    for v,d in dist.items():
        rho=sum(map(abs,v))
        B=penalty=0
        for z,levels in zip(v,runs):
            key=(tuple(sorted(levels.items())),z)
            if key not in cache:
                opt=projection(levels,z)
                assert opt==brute(levels,z)
                a,b=sorted((0,z))
                I=sum(val-1 for j,val in levels.items() if a<j<b)
                g=sum(levels.values())-len(levels)
                assert opt<=g-(I+1)//2
                cache[key]=(opt,(I+1)//2)
            opt,loss=cache[key]
            B+=opt
            penalty+=loss
        upper[v]=rho+2*B
        assert d<=upper[v]<=rho+2*(G-penalty)
        assert d<=R-3 and rho<=W-m
        assert E>=2+d+1-K
        assert r+2*E>=2+d+1-K+W-rho+2*penalty
    for w in outside:
        pred=set(neighbours(w))&cells
        assert min(dist[v] for v in pred)<=min(upper[v] for v in pred)
    return outside


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 10
    cache={}
    animals={frozenset([ZERO])}
    total=0
    for n in range(1,limit+1):
        total+=len(animals)
        children=set()
        for cells in animals:
            outside=test(cells,cache)
            if n<limit:
                children.update(cells|{v} for v in outside)
        print(n,len(animals),flush=True)
        animals=children
    print('rooted sets',total,'projection cases',len(cache))
````

## Reproduction file `check_projection.py`

````python
"""Check a path capacity formula against finite-state reachability."""
from itertools import product
import runs

def exact(caps,start):
    # Encode a walk by its final level and tuple of visit counts.
    seen={(start,tuple(int(i==start) for i in range(len(caps))))}
    best=[-1]*len(caps)
    length=0
    while seen:
        layer=set()
        for i,b in seen:
            best[i]=length
            for j in (i-1,i+1):
                if 0<=j<len(caps) and b[j]<caps[j]:
                    layer.add((j,b[:j]+(b[j]+1,)+b[j+1:]))
        length+=1
        seen=layer
    return best

count=0
for n in range(1,7):
    for caps in product(range(1,5),repeat=n):
        for s in range(n):
            r={i-s:k for i,k in enumerate(caps)}
            for t,b in enumerate(exact(caps,s)):
                k=runs.projection(r,t-s)
                if b!=abs(t-s)+2*k:
                    raise ValueError((caps,s,t,b,k))
                count+=1
print(count,'projection comparisons passed')
````

## Reproduction file `results.txt`

````text
1 1
2 3
3 9
4 28
5 90
6 282
7 875
8 2700
9 8271
10 25265
11 77088
rooted sets 114612 projection cases 570
````
