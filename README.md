# makefun-minimum-vertex-cover

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reyhanajasi/makefun-minimum-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reyhanajasi/makefun-minimum-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

`main.py` (Python 3.13, standard library only) reads a batch of undirected
graphs from the single file in `/input` and writes the exact minimum vertex
cover size of each graph, one integer per line, to `/output`.

Approach: minimum vertex cover = N − maximum independent set. Adjacency is
stored as integer bitmasks (duplicate edges collapse via OR). Each graph is
split into connected components; degree≤1 vertices are stripped into the
independent set; dense leafless cores are solved with a Tomita-style
maximum-clique branch and bound on the complement graph (greedy-colouring
bound over bitmask colour classes), and sparse or small cores with an
independent-set branch and bound (leaf reduction, maximum-degree branching,
greedy incumbent). Parsing is `map(int, data.split())` over the raw bytes.

For local testing, optional arguments override the paths:
`python3 main.py <input.in> <output.out>`.

## Run it

```sh
python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
