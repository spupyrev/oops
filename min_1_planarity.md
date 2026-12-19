# Min-1-planarity in OOPS

This is a proposed decision procedure for simple undirected graphs. The goal
is **one SAT instance, one solve**, with the same $n+m$ spine vertices and
$2m$ fixed segments as the [OOPS stack encoding](https://doi.org/10.7155/jgaa.v30i2.3114).
The proposed flag is `-min1`. The implementation and benchmarks are pending.

A drawing is [min-1-planar](https://doi.org/10.7155/jgaa.v28i2.2925) if at
least one edge at each crossing has only that crossing. We use simple drawings.
The crossing graph has one vertex per original edge and one adjacency per
crossing. Every component is a star, possibly a single edge or an isolated
vertex.

The idea is to **contract each crossing star to one point**. OOPS finds a
two-page embedding of the resulting simple bipartite graph. Additional clauses
describe how to restore parallel segments and reconnect the original edges at
each contracted point. All these decisions belong to the same CNF.

## Why parallel segments matter

Subdivide every edge $e=uv$ once as $u-d_e-v$. In a min-1-planar drawing,
planarize the crossings along a star center $h$ and contract the path from
its first crossing to its last. This identifies all division vertices of
the star at one vertex $z$. Subdivide uncrossed edges as usual.

For example, suppose $uv$ crosses $xA,yB,xC$ in that order.

~~~text
          x
         /|\
        / y \
       /  |  \
u ----+---+---+---- v
      |   |   |
      A   B   C
~~~

The rotation at $z$ can be $(u,x,y,x,v,C,B,A)$. There are two copies of
$xz$, with $yz$ between them. The spine has only one position for $x$.
Reading the neighbors of $z$ from the spine alone loses this information.

Keep one representative of each set of parallel segments in the stack
embedding. In this example, keep the first $xz$. To restore the second copy
after $y$, we must be able to separate $y$ from the neighbors on the other
side after removing $x$ and $z$. Section 3 encodes exactly this condition.

## 1. Allow ties of arbitrary size

Use the existing literal $\sigma(i,j)$ to mean that vertex $i$ strictly
precedes vertex $j$ on the spine, regardless of their numeric IDs.
Only division vertices may tie. Give **every** pair of distinct division
vertices both directed comparison variables, including pairs from incident
original edges. Keep the asymmetry clause

$$
\neg\sigma(i,j)\lor\neg\sigma(j,i).
$$

In `encodeRelativeVariables`, replace the two current clauses for each
all-division triple by the following clause for all six permutations of
distinct $i,j,k$ in that triple.

$$
\sigma(i,j)\lor\sigma(j,k)\lor\neg\sigma(i,k).
$$

This makes the non-strict order transitive. Together with asymmetry it
gives a total preorder. The current two clauses reject a three-way tie
even if the explicit at-most-two constraint is removed. Leave triples
containing an original vertex unchanged, since at most one pair can tie
in such a triple.

For distinct original edges define

$$
T_{ef}\iff\neg\sigma(d_e,d_f)\land\neg\sigma(d_f,d_e).
$$

Reuse the three synchronization clauses at the start of `encodeCross2Variables`
and treat $T_{ee}$ as true. A tie means two edges use the same quotient
vertex. Whether they cross is a separate decision determined in Section 4.
Omit the remainder of `encodeCross2Variables`, including the at-most-two,
K4 and IC constraints.

Call `encodeStackConstraints` unchanged. Copies of the same segment impose
identical restrictions on other segments. We can therefore interpret the
layout as a drawing of the simple quotient $H$ obtained by keeping one copy
of each segment.

## 2. Recover the rotation, including repeated neighbors

An incidence $p$ is an existing segment ID in $[0,2m)$. Write
$e(p)=\lfloor p/2\rfloor$ and $(x_p,d_{e(p)})=$ `graph.seg2edge_v2(p)`.
Write $p\sim q$ for $T_{e(p),e(q)}$. Each equivalence class gives the
incidences at one quotient vertex $z$.

Choose the smallest segment ID for each pair $(x,z)$ as its representative.
This works for any original drawing because we may delete any subset of
parallel copies while keeping one.

$$
\mathrm{rep}(p)\iff
\bigwedge_{q<p,\ x_q=x_p}\neg(p\sim q).
$$

Introduce $P(p,q)$ meaning that incidence $p$ precedes $q$ in an auxiliary
linear order. Use one Boolean per unordered pair, negate it for the reverse
comparison, and forbid the two directed cycles on each triple. A single
global order suffices because rotations at different quotient vertices
use disjoint sets of incidences. This order adds no vertices to the spine.

For tied representatives, force $P$ to agree with the rotation used in
`fillResultStack`. List left neighbors in increasing spine order followed by
right neighbors in decreasing order. For representatives $p,q$ of distinct
neighbors $x,y$ at $z$, the following rules implement this with existing
spine literals. Use $d_{e(p)}$ for $z$.

~~~text
rep(p) AND rep(q) AND (p ~ q) AND (x < y)  =>  (P(p,q) iff x < z)
rep(p) AND rep(q) AND (p ~ q) AND (y < x)  =>  (P(p,q) iff z < y)
~~~

Read the restriction of $P$ to each class cyclically. The choice of where
to cut the cycle is free, so extra copies can occur before the first or
after the last representative. The next constraints limit their positions.

## 3. Certify where each duplicate can go

**Insertion lemma.** Suppose a plane graph contains a reference edge
$r=xz$. We want to add another copy $p=xz$ at a specified gap around $z$.
The reference edge and the gap divide the remaining incidences at $z$ into
two intervals. Ignore incidences to $x$. Insertion is possible exactly when
no component of $H-\{x,z\}$ has neighbors of $z$ in both intervals.

**Necessity.** The two copies form a Jordan curve. A path between the two
sides avoiding $x,z$ would have to cross that curve.

**Sufficiency.** Color each component according to its interval, choosing
either color for components with no neighbor of $z$. If the gap borders
an edge to $x$, the incident face already contains $x$. Otherwise follow
the facial boundary walk through the gap. If the walk avoids $x$, every
portion away from $z$ preserves color. At $z$ the walk can change color
only at the specified gap, since it cannot use any edge to $x$. The two
sides of this gap have different colors, giving exactly one color change
on a closed walk, a contradiction. Thus the face reaches $x$, and a new
arc can be drawn through it. The argument allows repeated vertices on the
boundary walk.

**Several duplicates.** Insert them one at a time, always restricting the
target rotation to the copies currently present plus the next copy. The
two intervals only lose incidences when future copies are omitted. Adding
parallel edges never changes connectivity after deleting any pair of
vertices. At the original endpoint $x$ we are free to use any corner of
the face. Hence every step preserves all previously installed rotations
at division vertices.

### Clauses

For each potential duplicate $p$ with $x=x_p$ and $z=[d_{e(p)}]$, allocate
a Boolean $S_p(v)$ for each original or division vertex $v$. The following
constraints can be guarded by $\neg\mathrm{rep}(p)$. They express a
two-coloring constant on each component of $H-\{x,z\}$.

| Index range | Constraint |
| --- | --- |
| Every pair $i,j$ of original edges | $T_{ij}\Rightarrow S_p(d_i)=S_p(d_j)$ |
| Every segment $(v,d_f)$ with $v\ne x$ | $\neg T_{e(p),f}\Rightarrow S_p(v)=S_p(d_f)$ |

For every possible reference $r\ne p$ with $x_r=x$ and every incidence
$q$ with $x_q\ne x$, impose

$$
\mathrm{rep}(r)\land(p\sim r)\land(p\sim q)
\quad\Longrightarrow\quad
\bigl[S_p(x_q)\iff (P(p,q)\oplus P(r,q))\bigr].
$$

The XOR is true precisely when $q$ lies strictly between $r$ and $p$.
Include other duplicates among the choices of $q$. Testing representatives
alone would miss conflicts between insertions.

Each guarded equality needs two clauses, and each guarded XOR equivalence
needs four. Append the negated guard literals to each clause. No graph
search or connectivity variables beyond these colors are required.

## 4. Enforce min-1-planarity locally

Let $a,b$ be the two segment IDs of $e$ and $c,d$ those of $f$. For tied
edges define the alternation test using only $P$.

$$
\begin{aligned}
B_e(q)&=P(a,q)\oplus P(b,q),\\
A(e,f)&=B_e(c)\oplus B_e(d).
\end{aligned}
$$

Exactly one end of $f$ lies between the ends of $e$ when the two chords
cross. This works even when two incidences refer to the same original
vertex because their segment IDs are distinct.

Use one Boolean $C_e$ per original edge indicating a designated star
center. For every distinct pair impose

$$
\begin{aligned}
T_{ef}&\Rightarrow \neg C_e\lor\neg C_f,\\
T_{ef}\land A(e,f)&\Rightarrow C_e\lor C_f.
\end{aligned}
$$

For original edges sharing an endpoint also impose
$T_{ef}\Rightarrow\neg A(e,f)$. There is no need to select a center
in a class without crossings. In any class with a crossing, the two
implications force exactly one center and every crossing involves it.
An explicit actual-crossing literal $X_{ef}=T_{ef}\land A(e,f)$ is optional.

## Why one solve suffices

**From a drawing to SAT.** Contract the stars as above, choose their centers
and delete all nonrepresentative parallel segments. The resulting simple
plane bipartite graph admits the alternating stack layout preserving its
embedding. The [equatorial-line construction](https://page.math.tu-berlin.de/~felsner/Paper/geom-rep.pdf#page=11)
gives this for a plane quadrangulation. For a connected simple component
with at least two edges, one can complete each face by placing an even
cycle just inside its boundary walk, joining each boundary occurrence to
its own cycle vertex and quadrangulating the inner polygon. Delete the
added vertices and edges after obtaining the layout. Single edges and
isolated vertices are immediate, and component orders can be concatenated.
This augmentation is only for the proof.

Take $P$ from the full rotations before deleting copies, cutting each
cycle immediately before its first stack representative. Around a center
crossed by $k$ leaves the rotation has the form
$(u,a_1,\ldots,a_k,v,b_k,\ldots,b_1)$, with $a_i,b_i$ the two incidences
of leaf $i$. Only the center alternates with the leaves. The insertion
lemma supplies all required colors, so the drawing gives a satisfying
assignment.

**From SAT to a drawing.** Draw the simple quotient on the stacks, restore
the duplicates by Section 3, and take disjoint small disks around the
division vertices. In each disk reconnect the two ends of each original
edge as a chord, choosing generic boundary points in the prescribed order.
Every crossing occurs inside one disk and is exactly an alternating pair.
The center conditions allow each noncenter edge at most one crossing.
Adjacent edges never cross. This proves soundness without enumerating
crossing orders or calling a planarity checker after SAT.

## Integration checklist

1. In [src/main.cpp](src/main.cpp), register `-min1` in `prepareOptions` and
   set `Params::useMin1` in `initSATParams`. Start with undirected stack
   decisions only. Reject incompatible variants, directed input, cubic
   verification, fixed crossings, omitted transitivity and ordinary
   strengthening options. In particular, `-unsat=1` enables several of
   these automatically. Keep the ordinary planar shortcut. Bypass the
   remaining ordinary early exits and reducibility filters initially.
2. In [src/one_planar.cpp](src/one_planar.cpp), give `initCrossablePairs` an
   early min-1 branch that marks all distinct division pairs mergeable and
   returns before any ordinary reductions. In `encodeStackPlanar`, branch
   immediately after the two shared calls below. The new clauses must run
   regardless of the ordinary `-sat` optimization flag.

   ~~~cpp
   encodeRelativeVariables(model, graph, params);  // modified for min-1 triples
   encodeStackConstraints(model, graph);
   if (params.useMin1) {
     encodeTieVariables(model, graph);  // shared prefix of encodeCross2Variables
     encodeMin1Constraints(model, graph);
     return;
   }
   ~~~

3. Put the new code in `src/one_planar_min1.cpp`. The Makefile already picks
   up `src/*.cpp`. Declare the entry point and parameter in
   [src/one_planar.h](src/one_planar.h). Use `getCross2Var(n+i,n+j,...)` for
   distinct-edge ties and `addAuxVar()` for the other variables. Keep the
   auxiliary ID tables local for a decision-only implementation. Skip
   ordinary stack symmetry and crossing-specific propagators initially.
4. Reuse `initSATSolver` and `solveSATModel`. In `runSolver` return the
   decision without calling `fillResultStack` in this mode. In `isOnePlanar`
   return before `isPlanarWithCrossings`, sparsification and printing. These
   routines assume at most one crossing per edge. Reject drawing output
   until a dedicated decoder exists. Report min-1 verdicts distinctly in
   `testOnePlanar` and preserve timeout as unknown.

With $N=n+m$, the encoding uses $O(N^2)$ variables and $O(N^3)$ clauses.
The extra order on $2m$ incidences and color equalities can have substantial
constants. Measure them separately before optimizing.

## Tests for the implementation

- Exhaust the three-division case. There are 13 total preorders, including
  the all-tied case. Check that ties with original vertices are impossible.
- Pin rotations of two and three chords. Accept a single crossing and a
  two-leaf star. Reject a triangle of crossings and adjacent-edge crossings.
- Pin the rotation from the example. Allow the isolated $y$ side. Then
  add a path from $y$ to $A$ avoiding $x,z$ and require rejection of that
  **pinned rotation**. Include two duplicates with interleaved endpoints
  and a face with a repeated boundary vertex.
- On small graphs compare decisions with an independent exhaustive
  planarization oracle. Use it only in tests. Every known 1-planar input
  must be accepted. A negative ordinary 1-planarity result alone gives
  no expected min-1 verdict.
- Build with `make -j`, inspect `./oops -help` and rerun the ordinary NIC
  smoke tests in [AGENTS.md](AGENTS.md).
