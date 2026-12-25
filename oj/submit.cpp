
#include "../src/directed.hpp"
#include "../src/io.hpp"
#include "../src/matching.hpp"
#include "../src/weighted_matching.hpp"
#include "../src/planar.hpp"
#include "../src/sets_color.hpp"
#include "../src/weighted.hpp"

#if GTA_OJ == 1003
class GraphAlgorithms {
    gta::Graph graph;
public:
    GraphAlgorithms(int n, const std::vector<std::pair<int, int>>& edges) : graph(n) {
        for (auto [u, v] : edges) graph.insert(u - 1, v - 1);
    }
    std::vector<int> articulation_points() const {
        auto points = gta::indices(gta::lowlink(graph, false).cut);
        for (int& u : points) ++u;
        return points;
    }
    bool is_bipartite() const { return gta::bipartition(graph).has_value(); }
    std::vector<int> euler_trail() const {
        auto result = gta::hierholzer(graph);
        if (!result) return {};
        for (int& u : result->vertices) ++u;
        return result->vertices;
    }
};
#else
using namespace gta;
using std::cin;
using std::cout;

Graph graph_case(bool directed = false, bool weighted = false, int base = 1) {
    int n, m;
    cin >> n >> m;
    return read_graph(cin, n, m, directed, weighted, base);
}

Graph bipartite_case(int base, std::vector<int>& part) {
    int left, right, m;
    cin >> left >> right >> m;
    Graph g(left + right);
    part.assign(g.n, 1);
    std::fill_n(part.begin(), left, 0);
    for (int i = 0; i < m; ++i) {
        int u, v;
        cin >> u >> v;
        g.insert(u - base, left + v - base);
    }
    return g;
}

int main() {
    std::ios::sync_with_stdio(false);
    cin.tie(nullptr);

#if GTA_OJ == 1005 || GTA_OJ == 8435 || GTA_OJ == 2006
    const int base = GTA_OJ == 2006 ? 0 : 1;
    auto g = graph_case(false, false, base);
    std::vector<std::vector<int>> blocks;
    auto r = lowlink(g);
    for (auto& b : r.blocks) blocks.push_back(std::move(b.vertices));
    groups(blocks, base);
#elif GTA_OJ == 1006 || GTA_OJ == 3386
    int tests = 1;
    if constexpr (GTA_OJ == 1006) cin >> tests;
    while (tests--) {
        std::vector<int> part;
        auto g = bipartite_case(1, part);
        cout << hopcroft_karp(g, part).edges.size() << '\n';
    }
#elif GTA_OJ == 1007
    int n, m, source;
    Weight maximum;
    cin >> n >> m >> source >> maximum;
    auto g = read_graph(cin, n, m, false, true, 1);
    auto dist = dijkstra(g, source - 1).distance;
    std::vector<int> tight_count(n);
    for (auto [u, v, w] : g.edges) {
        if (dist[u] + w == dist[v]) ++tight_count[v];
        if (dist[v] + w == dist[u]) ++tight_count[u];
    }
    Weight answer = 0;
    for (auto [u, v, w] : g.edges) {
        if (dist[u] > dist[v]) std::swap(u, v);
        answer += std::max<Weight>(0, dist[v] - dist[u] - 1);
        if (dist[u] + w == dist[v] && tight_count[v] == 1) answer += maximum - w;
    }
    cout << answer << '\n';
#elif GTA_OJ == 1008 || GTA_OJ == 5905
    auto g = graph_case(true, true);
    std::vector<std::vector<Weight>> rows;
    try { rows = johnson(g); }
    catch (const std::invalid_argument&) { cout << "-1\n"; return 0; }
    for (int i = 0; i < g.n; ++i) {
        Weight aggregate = 0;
        for (int j = 0; j < g.n; ++j) {
            Weight d = rows[i][j];
            if constexpr (GTA_OJ == 5905) aggregate += (j + 1LL) * (d == inf ? 1000000000 : d);
            else aggregate ^= (j + 1LL) + (d == inf ? 0 : (d < 0 ? -d : d));
        }
        if constexpr (GTA_OJ == 5905) cout << aggregate << '\n';
        else cout << (i ? " " : "") << aggregate;
    }
    if constexpr (GTA_OJ == 1008) cout << '\n';
#elif GTA_OJ == 1010
    int tests;
    cin >> tests;
    while (tests--) {
        auto scc = tarjan(graph_case(true));
        cout << std::count_if(scc.groups.begin(), scc.groups.end(),
                              [](const auto& group) { return group.size() > 1; }) << '\n';
    }
#elif GTA_OJ == 1013
    int tests;
    cin >> tests;
    while (tests--) {
        auto g = graph_case();
        auto cover = minimum_edge_cover(g);
        if (!cover) { cout << "-1\n"; continue; }
        cout << cover->size() << '\n';
        for (int id : *cover) cout << g.edges[id].u + 1 << ' ' << g.edges[id].v + 1 << '\n';
    }
#elif GTA_OJ == 1015
    int tests;
    cin >> tests;
    while (tests--) cout << (dmp(graph_case()) ? "YES\n" : "NO\n");
#elif GTA_OJ == 3366 || GTA_OJ == 2008
    const int base = GTA_OJ == 2008 ? 0 : 1;
    auto r = kruskal(graph_case(false, true, base));
    if (r.trees != 1) cout << "orz\n";
    else cout << r.cost << '\n';
    if constexpr (GTA_OJ == 2008) line(r.edges);
#elif GTA_OJ == 3376
    int n, m, s, t;
    cin >> n >> m >> s >> t;
    auto g = read_graph(cin, n, m, true, true, 1);
    cout << max_flow(g, s - 1, t - 1, FlowMethod::dinic).value << '\n';
#elif GTA_OJ == 3388
    auto points = indices(lowlink(graph_case(), false).cut);
    for (int& u : points) ++u;
    cout << points.size() << '\n';
    line(points);
#elif GTA_OJ == 4779
    int n, m, source;
    cin >> n >> m >> source;
    auto g = read_graph(cin, n, m, true, true, 1);
    auto d = dijkstra(g, source - 1).distance;
    for (auto& value : d) if (value == inf) value = 2147483647;
    line(d);
#elif GTA_OJ == 8436 || GTA_OJ == 2007
    const int base = GTA_OJ == 2007 ? 0 : 1;
    auto g = graph_case(false, false, base);
    groups(components(g, lowlink(g, false).bridge), base);
#elif GTA_OJ == 2001
    auto g = graph_case(false, false, 0);
    auto m = blossom(g);
    cout << m.edges.size() << '\n';
    for (int id : m.edges) cout << g.edges[id].u << ' ' << g.edges[id].v << '\n';
#elif GTA_OJ == 2009
    auto g = graph_case(false, true, 0);
    auto m = weighted_blossom(g);
    cout << m.edges.size() << ' ' << m.weight << '\n';
    for (int id : m.edges) cout << g.edges[id].u << ' ' << g.edges[id].v << '\n';
#elif GTA_OJ == 10296
    int n, m;
    while (cin >> n && n != 0) {
        cin >> m;
        auto g = read_graph(cin, n, m, false, true, 1);
        cout << postman(g).cost << '\n';
    }
#elif GTA_OJ == 2002 || GTA_OJ == 2003
    int tests;
    cin >> tests;
    while (tests--) {
        auto g = graph_case(GTA_OJ == 2003, false, 0);
        auto trail = hierholzer(g);
        cout << (trail ? "Yes\n" : "No\n");
        if (trail) {
            line(trail->vertices);
            line(trail->edges);
        }
    }
#elif GTA_OJ == 2004
    groups(tarjan(graph_case(true, false, 0)).groups);
#elif GTA_OJ == 2005
    std::vector<int> part;
    auto g = bipartite_case(0, part);
    auto colors = bipartite_edge_coloring(g, part);
    cout << maximum_degree(g) << '\n';
    for (int c : colors) cout << c - 1 << '\n';
#else
#error Unknown submission target
#endif
}
#endif
