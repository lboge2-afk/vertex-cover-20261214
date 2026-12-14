[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lboge2-afk/vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lboge2-afk/vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover — BBMC complement clique kernel

Exact minimum vertex cover solver in Python 3.13 (standard library only),
built for the make.fun Minimum Vertex Cover bounty. It reads a batch of
graphs (up to 64 graphs, up to 40 vertices each) from `/input/<id>.in` and
writes one minimum-cover size per graph to `/output/<id>.out`.

Bitmask reductions shrink each graph first: isolated and leaf vertices,
degree-2 folding (and the adjacent-neighbour triangle rule), then
component splitting. Sparse
bipartite components are solved by Koenig's theorem (maximum matching),
and the rest go to a bitmask BBMC maximum-clique search on the complement
graph with a colour cutoff (vertices that cannot beat the incumbent are
kept out of the branch order), seeded by a first-fit clique. Minimum
cover = vertices − maximum independent set.
