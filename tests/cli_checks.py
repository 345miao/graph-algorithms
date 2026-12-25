
"""Exercise the normal command line and submit-ready input/output interfaces."""
import subprocess

PATH = "4 3\n0 1\n1 2\n2 3\n"
TRIANGLE = "3 3\n0 1\n1 2\n2 0\n"
SPARSE = "4 3\n0 1 2\n0 2 9\n1 2 3\n"
NETWORK = "4 5\n0 1 3\n0 2 2\n1 2 1\n1 3 2\n2 3 3\n0 3\n"

CLI = {
    "adjacency": (PATH, "1:0 0:0 2:1 1:1 3:2 2:2"),
    "matrix": (PATH, "0 1 0 0 1 0 1 0 0 1 0 1 0 0 1 0"),
    "complement": ("3 1\n0 1\n", "3 2 0 2 1 1 2 1"),
    "union": ("2 1\n0 1\n3 1\n0 2\n", "3 2 0 1 1 0 2 1"),
    "intersection": ("3 1\n0 1\n3 1\n1 0\n", "3 1 0 1 1"),
    "difference": ("3 1\n0 1\n3 1\n1 0\n", "3 0"),
    "xor": ("2 1\n0 1\n3 1\n0 2\n", "3 2 0 1 1 0 2 1"),
    "disjoint-union": ("2 1\n0 1\n1 0\n", "3 1 0 1 1"),
    "join": ("2 1\n0 1\n1 0\n", "3 3 0 1 1 0 2 1 1 2 1"),
    "delete-edges": (PATH + "1 1\n", "4 2 0 1 1 2 3 1"),
    "delete-vertices": (PATH + "1 0\n", "3 2 0 1 1 1 2 1"),
    "vertex-induced": (PATH + "3 0 2 3\n", "3 1 1 2 1"),
    "edge-induced": (PATH + "1 2\n", "2 1 0 1 1"),
    "bfs": (PATH + "0\n", "0 1 2 3 -1 0 1 2 0 1 2 3"),
    "dfs": (PATH + "0\n", "0 1 2 3 -1 0 1 2 0 1 2 3"),
    "components": ("3 1\n1 2\n", "2 1 0 2 1 2"),
    "cuts": (PATH, "1 2 0 1 2"),
    "blocks": (TRIANGLE, None),
    "edge-blocks": (PATH, "4 1 0 1 1 1 2 1 3"),
    "vertex-connectivity": (TRIANGLE, "2"),
    "edge-connectivity": (TRIANGLE, "2"),
    "forest": (TRIANGLE, "NO"),
    "tree": (PATH, "YES"),
    "bipartite": (TRIANGLE, "NO"),
    "fleury": (TRIANGLE, "YES 0 1 2 0 0 1 2"),
    "hierholzer": (TRIANGLE, "YES 0 1 2 0 0 1 2"),
    "euler-partition": (TRIANGLE, "1 0 1 2 0 0 1 2"),
    "hamilton-path": (PATH, "YES 3 2 1 0"),
    "hamilton-cycle": (PATH, "NO"),
    "hungarian": (PATH, "2 0 2"),
    "hopcroft-karp": (PATH, "2 0 2"),
    "blossom": (PATH, "2 0 2"),
    "perfect-matching": (TRIANGLE, "NO"),
    "weighted-matching": (SPARSE, "9 1 1"),
    "dijkstra --directed": (SPARSE + "0\n", "0 2 5 INF -1 0 1 -1 -1 0 2 -1"),
    "bellman-ford --directed": ("4 3\n0 1 1\n1 1 -1\n1 2 4\n0\n", "0 -INF -INF INF -1 -1 -1 -1 -1 -1 -1 -1"),
    "floyd-warshall --directed": (SPARSE, "0 2 5 INF INF 0 3 INF INF INF 0 INF INF INF INF 0"),
    "johnson --directed": (SPARSE, "0 2 5 INF INF 0 3 INF INF INF 0 INF INF INF INF 0"),
    "prim": (SPARSE, "5 2 0 2"),
    "kruskal": (SPARSE, "5 2 0 2"),
    "postman": ("3 2\n0 1 2\n1 2 3\n", "10 0 1 2 1 0 0 1 1 0"),
    "nearest-neighbor": ("3 3\n0 1 2\n0 2 3\n1 2 4\n0\n", "9 0 1 2 0"),
    "christofides": ("3 3\n0 1 2\n0 2 3\n1 2 4\n0\n", "9 0 1 2 0"),
    "orientation": (TRIANGLE, "YES 0 1 1 2 2 0"),
    "scc": ("3 3\n0 1\n1 0\n1 2\n", "2 2 1 0 1 2"),
    "condensation": ("3 3\n0 1\n1 0\n1 2\n", "0 0 1 2 1 0 1 1"),
    "ford-fulkerson": (NETWORK, "5 3 2 1 2 3 0"),
    "edmonds-karp": (NETWORK, "5 3 2 1 2 3 0"),
    "dinic": (NETWORK, "5 3 2 1 2 3 0"),
    "edge-cover": (PATH, "2 0 2"),
    "maximal-matching": (PATH, "2 0 2"),
    "independent-set": (PATH, "2 0 2"),
    "vertex-cover": (PATH, "4 0 1 2 3"),
    "dominating-set": (PATH, "2 2 0"),
    "max-degree-matching": (PATH, None),
    "bipartite-edge-color": (PATH, None),
    "edge-color": (TRIANGLE, None),
    "vertex-color": (TRIANGLE, "3 1 2 3"),
    "planar": (TRIANGLE, None),
    "planar-dual": (PATH, "1 3 0 0 1 0 0 1 0 0 1"),
    "face-color": (TRIANGLE, "2 2 1"),
}

OJ = {
    "P1003": ("", ""),
    "P1005": ("4 4\n1 2\n1 2\n2 2\n2 3\n", "3 2 2 3 2 1 2 1 4"),
    "P1006": ("2\n2 2 3\n1 1\n1 2\n2 1\n1 1 0\n", "2 0"),
    "P1007": ("4 6 1 5\n1 2 2\n2 3 2\n2 4 1\n1 3 5\n3 4 3\n1 4 4\n", "17"),
    "P1008": ("4 6\n1 2 2\n1 3 3\n2 3 -1\n3 1 -1\n2 4 -1\n3 4 -2\n", "4 2 4 4"),
    "P1010": ("2\n3 3\n1 2\n2 1\n2 3\n1 1\n1 1\n", "1 0"),
    "P1013": ("1\n4 3\n1 2\n2 3\n3 4\n", "2 1 2 3 4"),
    "P1015": ("2\n3 3\n1 2\n2 3\n3 1\n6 9\n1 4\n1 5\n1 6\n2 4\n2 5\n2 6\n3 4\n3 5\n3 6\n", "YES NO"),
    "P3366": ("4 3\n1 2 2\n1 3 9\n2 3 3\n", "orz"),
    "P3376": ("3 5 1 3\n1 2 3000000000\n2 3 3000000000\n2 1 7\n1 3 2\n1 1 9\n", "3000000002"),
    "P3386": ("2 2 3\n1 1\n1 2\n2 1\n", "2"),
    "P3388": ("4 3\n1 2\n2 3\n2 3\n", "1 2"),
    "P4779": ("3 3 1\n1 2 2\n1 3 9\n2 3 3\n", "0 2 5"),
    "P5905": ("2 1\n1 2 -5\n", "-10 1000000000"),
    "P8435": ("4 4\n1 2\n1 2\n2 2\n2 3\n", "3 2 2 3 2 1 2 1 4"),
    "P8436": ("3 4\n1 2\n1 2\n2 2\n2 3\n", "2 2 1 2 1 3"),
    "general_matching": (PATH, "2 0 1 2 3"),
    "eulerian_trail_undirected": ("1\n" + TRIANGLE, "Yes 0 1 2 0 0 1 2"),
    "eulerian_trail_directed": ("1\n3 3\n1 1\n0 1\n1 2\n", "Yes 0 1 1 2 1 0 2"),
    "scc": ("3 3\n0 1\n1 0\n1 2\n", "2 2 1 0 1 2"),
    "bipartite_edge_coloring": ("1 2 3\n0 0\n0 0\n0 1\n", None),
    "biconnected_components": ("3 2\n0 1\n1 2\n", "2 2 1 2 2 0 1"),
    "two_edge_connected_components": ("3 2\n0 1\n0 1\n", "2 2 0 1 1 2"),
    "general_weighted_matching": ("4 3\n0 2 1\n1 3 1\n1 2 3\n", "1 3 1 2"),
    "UVA10296": ("3 2\n1 2 2\n2 3 3\n3 3\n1 2 1\n2 3 2\n3 1 3\n0\n", "10 6"),
    "minimum_spanning_tree": ("3 3\n0 1 2\n0 2 9\n1 2 3\n", "5 0 2"),
}


def call(exe, args, data):
    result = subprocess.run([str(exe), *args], input=data, text=True,
                            capture_output=True, timeout=20)
    assert result.returncode == 0, (args, result.returncode, result.stderr)
    return result.stdout


def check_cli(exe):
    for command, (data, expected) in CLI.items():
        output = call(exe, command.split(), data)
        if expected is not None:
            assert output.split() == expected.split(), (command, output, expected)
        else:
            assert output.strip(), command
    error = subprocess.run([str(exe), "dijkstra"], input="2 1\n0 1 -1\n0\n",
                           text=True, capture_output=True, timeout=20)
    assert error.returncode == 2 and "nonnegative" in error.stderr
    help_lines = call(exe, ["--help"], "").splitlines()
    advertised = {line.split()[0] for line in help_lines if line.startswith("  ")}
    assert advertised == {command.split()[0] for command in CLI}, "missing CLI smoke test"
    print(f"{len(CLI)} CLI commands plus invalid input checked.")


def check_oj(target, exe):
    data, expected = OJ[target]
    output = call(exe, [], data)
    if expected is not None:
        assert output.split() == expected.split(), (target, output, expected)
    else:
        count, *colors = map(int, output.split())
        assert count == 3 and sorted(colors) == [0, 1, 2], (target, output)
