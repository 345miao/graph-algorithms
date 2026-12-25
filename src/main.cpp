
#include "directed.hpp"
#include "io.hpp"
#include "face_color.hpp"
#include "sets_color.hpp"
#include "weighted.hpp"

using namespace gta;
using std::cin;
using std::cout;
using std::string;

const std::map<string, string> commands{
    {"matrix", "adjacency multiplicities"}, {"adjacency", "neighbor:edge-id lists"},
    {"complement", "simple-graph complement"}, {"union", "simple-graph union"},
    {"intersection", "simple-graph intersection"}, {"difference", "edge-set difference"},
    {"xor", "edge-set symmetric difference"}, {"disjoint-union", "disjoint graph union"},
    {"join", "join of disjoint undirected simple graphs"}, {"delete-edges", "delete edge IDs"},
    {"delete-vertices", "delete vertices and renumber"},
    {"vertex-induced", "vertex-induced and renumbered subgraph"},
    {"edge-induced", "edge-induced and renumbered subgraph"},
    {"dfs", "DFS order, parents and depths"}, {"bfs", "BFS order, parents and distances"},
    {"components", "undirected or weak components"}, {"cuts", "articulations and bridges"},
    {"blocks", "vertex-biconnected blocks"}, {"edge-blocks", "2-edge-connected components"},
    {"vertex-connectivity", "global vertex connectivity"},
    {"edge-connectivity", "global edge connectivity"},
    {"forest", "forest predicate"}, {"tree", "tree predicate"},
    {"bipartite", "DFS bipartition"}, {"fleury", "undirected Euler trail"},
    {"hierholzer", "undirected or directed Euler trail"}, {"euler-partition", "edge-disjoint trails"},
    {"hamilton-path", "Hamilton path by subset DP"}, {"hamilton-cycle", "Hamilton cycle by subset DP"},
    {"hungarian", "bipartite DFS augmenting paths"}, {"hopcroft-karp", "layered bipartite matching"},
    {"weighted-matching", "maximum-weight general matching"},
    {"blossom", "general maximum cardinality matching"}, {"perfect-matching", "perfect matching"},
    {"dijkstra", "nonnegative single-source shortest paths"},
    {"bellman-ford", "single-source shortest paths with negative cycles"},
    {"floyd-warshall", "all-pairs shortest paths with negative cycles"},
    {"johnson", "sparse all-pairs shortest paths without negative cycles"},
    {"prim", "Prim minimum spanning forest"}, {"kruskal", "Kruskal minimum spanning forest"},
    {"postman", "Edmonds-Johnson undirected Chinese postman tour"},
    {"nearest-neighbor", "nearest-neighbor TSP tour"}, {"christofides", "Christofides-Serdyukov TSP"},
    {"orientation", "strong orientation"}, {"scc", "Tarjan SCCs"},
    {"condensation", "deduplicated SCC DAG"},
    {"ford-fulkerson", "integer max flow with DFS augmenting paths"},
    {"edmonds-karp", "integer max flow with BFS augmenting paths"},
    {"dinic", "integer max flow with blocking flow"},
    {"edge-cover", "minimum edge cover"}, {"maximal-matching", "greedy maximal matching"},
    {"independent-set", "greedy maximal vertex independent set"},
    {"vertex-cover", "2-approximate vertex cover"}, {"dominating-set", "greedy dominating set"},
    {"max-degree-matching", "match every maximum-degree vertex of a bipartite graph"},
    {"bipartite-edge-color", "divide-and-conquer bipartite edge coloring"},
    {"edge-color", "Misra-Gries edge coloring"}, {"vertex-color", "greedy vertex coloring"},
    {"planar", "DMP planarity and facial cycles by block"},
    {"planar-dual", "dual of a planar embedding of a simple graph"},
    {"face-color", "at most five colors for the faces of a simple planar graph"}
};

void help() {
    cout << "Usage: graph_lab <algorithm> [--directed] [--weighted]\n"
         << "Input: n m, then m lines u v [w], all IDs zero-based.\n"
         << "BFS/DFS/SSSP/TSP append source; flow appends source sink.\n"
         << "Weighted algorithms read w automatically; see README.md for all formats.\n";
    for (const auto& [key, description] : commands) cout << "  " << key << "  " << description << '\n';
}

int integer() {
    int value;
    require(static_cast<bool>(cin >> value), "expected an integer");
    return value;
}

void print_set(const std::vector<int>& values) {
    cout << values.size() << '\n';
    line(values);
}

void print_trail(const std::optional<Trail>& trail) {
    if (!trail) { cout << "NO\n"; return; }
    cout << "YES\n";
    line(trail->vertices);
    line(trail->edges);
}

void print_colors(const std::vector<int>& colors) {
    cout << (colors.empty() ? 0 : *std::max_element(colors.begin(), colors.end())) << '\n';
    line(colors);
}

std::vector<int> require_bipartite(const Graph& g) {
    auto part = bipartition(g);
    require(part.has_value(), "requires a bipartite graph");
    return std::move(*part);
}

void transform(const Graph& g, const string& cmd, bool weighted) {
    if (cmd == "complement") {
        write_graph(set_operation(g, Graph(g.n, g.directed), cmd));
        return;
    }
    if (cmd == "delete-edges" || cmd == "delete-vertices" ||
        cmd == "edge-induced" || cmd == "vertex-induced") {
        bool vertices = cmd == "delete-vertices" || cmd == "vertex-induced";
        bool induced = cmd == "vertex-induced" || cmd == "edge-induced";
        int k = integer(), count = vertices ? g.n : g.size();
        require(k >= 0, "negative deletion count");
        std::vector<bool> erased(count, induced);
        while (k--) {
            int id = integer();
            require(0 <= id && id < count, "deletion ID out of range");
            erased[id] = !induced;
        }
        std::vector<bool> omit_vertex(g.n, cmd == "edge-induced");
        if (vertices) omit_vertex = erased;
        if (cmd == "edge-induced")
            for (int id = 0; id < g.size(); ++id)
                if (!erased[id]) omit_vertex[g.edges[id].u] = omit_vertex[g.edges[id].v] = false;
        std::vector<int> renumber(g.n);
        int n = 0;
        for (int u = 0; u < g.n; ++u)
            renumber[u] = omit_vertex[u] ? -1 : n++;
        Graph result(n, g.directed);
        for (int id = 0; id < g.size(); ++id) {
            auto [u, v, w] = g.edges[id];
            if ((!vertices && erased[id]) || renumber[u] < 0 || renumber[v] < 0) continue;
            result.insert(renumber[u], renumber[v], w);
        }
        write_graph(result);
        return;
    }
    int n = integer(), m = integer();
    Graph other = read_graph(cin, n, m, g.directed, weighted);
    if (cmd == "disjoint-union" || cmd == "join") {
        require(g.n <= std::numeric_limits<int>::max() - n, "too many vertices");
        Graph result(g.n + n, g.directed);
        for (auto [u, v, w] : g.edges) result.insert(u, v, w);
        for (auto [u, v, w] : other.edges) result.insert(u + g.n, v + g.n, w);
        if (cmd == "join") {
            g.undirected();
            g.simple();
            other.simple();
            for (int u = 0; u < g.n; ++u)
                for (int v = g.n; v < result.n; ++v) result.insert(u, v);
        }
        write_graph(result);
    } else write_graph(set_operation(g, other, cmd));
}

void run(const string& cmd, const Graph& g, bool weighted) {
    if (cmd == "matrix") {
        for (const auto& row : matrix(g, false)) line(row);
    } else if (cmd == "adjacency") {
        for (const auto& adj : g.adj) {
            std::vector<string> entries;
            for (auto [v, id] : adj) entries.push_back(std::to_string(v) + ":" + std::to_string(id));
            line(entries);
        }
    } else if (cmd == "dfs" || cmd == "bfs") {
        auto r = traverse(g, integer(), cmd == "bfs");
        line(r.order);
        line(r.parent);
        line(r.distance);
    } else if (cmd == "components") {
        groups(g.directed ? components(g.underlying()) : components(g));
    } else if (cmd == "cuts" || cmd == "blocks" || cmd == "edge-blocks") {
        auto r = lowlink(g, cmd == "blocks");
        if (cmd == "cuts") {
            line(indices(r.cut));
            line(indices(r.bridge));
        } else if (cmd == "edge-blocks") groups(components(g, r.bridge));
        else {
            cout << r.blocks.size() << '\n';
            for (const auto& block : r.blocks) {
                cout << block.vertices.size() << ' ' << block.edges.size() << '\n';
                line(block.vertices);
                line(block.edges);
            }
        }
    } else if (cmd == "vertex-connectivity" || cmd == "edge-connectivity") {
        bool vertex = cmd == "vertex-connectivity";
        auto [k, l] = connectivity(g, vertex, !vertex);
        cout << (vertex ? k : l) << '\n';
    } else if (cmd == "tree" || cmd == "forest") {
        bool answer = forest(g);
        if (cmd == "tree") answer = answer && g.n > 0 && g.size() == g.n - 1;
        cout << (answer ? "YES\n" : "NO\n");
    } else if (cmd == "bipartite") {
        auto part = bipartition(g);
        cout << (part ? "YES\n" : "NO\n");
        if (part) line(*part);
    } else if (cmd == "fleury" || cmd == "hierholzer") {
        print_trail(cmd == "fleury" ? fleury(g) : hierholzer(g));
    } else if (cmd == "euler-partition") {
        auto walks = euler_partition(g);
        cout << walks.size() << '\n';
        for (const auto& walk : walks) {
            line(walk.vertices);
            line(walk.edges);
        }
    } else if (cmd == "hamilton-path" || cmd == "hamilton-cycle") {
        auto path = hamiltonian(g, cmd == "hamilton-cycle");
        cout << (path ? "YES\n" : "NO\n");
        if (path) line(*path);
    } else if (cmd == "hungarian" || cmd == "hopcroft-karp" ||
               cmd == "blossom" || cmd == "perfect-matching") {
        Matching r;
        if (cmd == "blossom" || cmd == "perfect-matching") {
            g.undirected();
            auto part = bipartition(g);
            r = cmd == "perfect-matching" && part ? hopcroft_karp(g, *part) : blossom(g);
        } else {
            auto part = require_bipartite(g);
            r = cmd == "hungarian" ? hungarian(g, part) : hopcroft_karp(g, part);
        }
        if (cmd == "perfect-matching") {
            bool perfect = 2 * r.edges.size() == static_cast<std::size_t>(g.n);
            cout << (perfect ? "YES\n" : "NO\n");
            if (!perfect) return;
        }
        print_set(r.edges);
    } else if (cmd == "weighted-matching") {
        auto r = weighted_blossom(g);
        cout << r.weight << ' ' << r.edges.size() << '\n';
        line(r.edges);
    } else if (cmd == "dijkstra" || cmd == "bellman-ford") {
        int source = integer();
        g.vertex(source);
        auto r = cmd == "dijkstra" ? dijkstra(g, source) : bellman_ford(g, source);
        for (int u = 0; u < g.n; ++u) {
            if (!r.unbounded[u]) continue;
            r.distance[u] = -inf;
            r.parent[u] = r.parent_edge[u] = -1;
        }
        distances(r.distance);
        line(r.parent);
        line(r.parent_edge);
    } else if (cmd == "floyd-warshall" || cmd == "johnson") {
        for (const auto& row : cmd == "johnson" ? johnson(g) : floyd_warshall(g)) distances(row);
    } else if (cmd == "prim" || cmd == "kruskal") {
        auto r = cmd == "prim" ? prim(g) : kruskal(g);
        cout << r.cost << ' ' << r.trees << '\n';
        line(r.edges);
    } else if (cmd == "postman") {
        auto r = postman(g);
        cout << r.cost << '\n';
        line(r.trail.vertices);
        line(r.trail.edges);
    } else if (cmd == "nearest-neighbor" || cmd == "christofides") {
        auto r = tsp(g, integer(), cmd == "christofides");
        cout << r.cost << '\n';
        line(r.trail.vertices);
    } else if (cmd == "orientation") {
        auto r = strong_orientation(g);
        cout << (r ? "YES\n" : "NO\n");
        if (r) for (auto [u, v] : *r) cout << u << ' ' << v << '\n';
    } else if (cmd == "scc" || cmd == "condensation") {
        auto r = tarjan(g);
        if (cmd == "scc") groups(r.groups);
        else {
            line(r.id);
            write_graph(condensation(g, r));
        }
    } else if (cmd == "ford-fulkerson" || cmd == "edmonds-karp" || cmd == "dinic") {
        int source = integer(), sink = integer();
        auto method = FlowMethod::depth_first;
        if (cmd == "edmonds-karp") method = FlowMethod::edmonds_karp;
        if (cmd == "dinic") method = FlowMethod::dinic;
        auto r = max_flow(g, source, sink, method);
        cout << r.value << '\n';
        line(r.edge_flow);
        line(indices(r.source_side));
    } else if (cmd == "edge-cover") {
        auto edges = minimum_edge_cover(g);
        if (edges) print_set(*edges);
        else cout << "NO\n";
    } else if (cmd == "maximal-matching") {
        print_set(maximal_matching(g));
    } else if (cmd == "independent-set" || cmd == "dominating-set" || cmd == "vertex-cover") {
        if (cmd == "independent-set") print_set(greedy_independent_set(g));
        if (cmd == "dominating-set") print_set(greedy_dominating_set(g));
        if (cmd == "vertex-cover") print_set(approximate_vertex_cover(g));
    } else if (cmd == "bipartite-edge-color" || cmd == "max-degree-matching") {
        auto part = require_bipartite(g);
        if (cmd == "bipartite-edge-color") print_colors(bipartite_edge_coloring(g, part));
        else print_set(max_degree_matching(g, part));
    } else if (cmd == "edge-color" || cmd == "vertex-color") {
        print_colors(cmd == "edge-color" ? misra_gries(g) : greedy_vertex_coloring(g));
    } else if (cmd == "planar-dual" || cmd == "face-color") {
        auto dual = planar_dual(g);
        if (!dual) cout << "NO\n";
        else if (cmd == "planar-dual") write_graph(*dual);
        else print_colors(color_faces(*dual));
    } else if (cmd == "planar") {
        auto embedding = dmp(g);
        cout << (embedding ? "YES\n" : "NO\n");
        if (embedding) {
            cout << embedding->size() << '\n';
            for (const auto& faces : *embedding) groups(faces);
        }
    } else transform(g, cmd, weighted);
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    cin.tie(nullptr);
    if (argc == 1 || string(argv[1]) == "--help") {
        help();
        return 0;
    }
    try {
        string cmd = argv[1];
        require(commands.count(cmd) != 0, "unknown algorithm; see --help");
        const std::set<string> with_weights{"dijkstra", "bellman-ford", "floyd-warshall", "johnson",
            "prim", "kruskal", "postman", "nearest-neighbor", "christofides", "weighted-matching",
            "ford-fulkerson", "edmonds-karp", "dinic"};
        bool weighted = with_weights.count(cmd) != 0;
        bool directed = cmd == "ford-fulkerson" || cmd == "edmonds-karp" || cmd == "dinic" ||
                        cmd == "scc" || cmd == "condensation";
        for (int i = 2; i < argc; ++i) {
            string flag = argv[i];
            if (flag == "--directed") directed = true;
            else if (flag == "--weighted") weighted = true;
            else require(false, "unknown option; see --help");
        }
        int n = integer(), m = integer();
        auto graph = read_graph(cin, n, m, directed, weighted);
        if (cmd == "floyd-warshall")
            for (auto e : graph.edges)
                require(e.w > -inf / std::max(1, n) && e.w < inf / std::max(1, n),
                        "Floyd-Warshall weight magnitude is too large for this graph");
        run(cmd, graph, weighted);
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 2;
    }
}
