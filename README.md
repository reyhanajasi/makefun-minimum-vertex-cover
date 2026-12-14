# Minimum Vertex Cover — Fast Exact Solver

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
