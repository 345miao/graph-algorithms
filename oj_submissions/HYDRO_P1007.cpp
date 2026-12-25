#define GTA_OJ 1007
#include <algorithm>
#include <cstdint>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace gta {
using Weight = std::int64_t;

constexpr Weight inf = std::numeric_limits<Weight>::max() / 4;

inline void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}

inline Weight add(Weight a, Weight b) {
    if (a == inf || b == inf) return inf;
    if (a <= -inf || b <= -inf || a + b >= inf || a + b <= -inf)
        throw std::overflow_error("weight calculation exceeds supported range");
    return a + b;
}

struct Edge { int u, v; Weight w; };

struct Arc { int to, id; };

struct Graph {
    int n;
    bool directed;
    std::vector<Edge> edges;
    std::vector<std::vector<Arc>> adj;

    explicit Graph(int vertices, bool is_directed = false)
        : n(vertices), directed(is_directed) {
        require(n >= 0, "negative vertex count");
        adj.resize(n);
    }

    void vertex(int u) const { require(0 <= u && u < n, "vertex out of range"); }
    int size() const { return static_cast<int>(edges.size()); }

    void insert(int u, int v, Weight w = 1) {
        vertex(u);
        vertex(v);
        require(-inf < w && w < inf, "weight out of range");
        require(edges.size() < static_cast<std::size_t>(std::numeric_limits<int>::max()),
                "too many edges");
        int id = size();
        edges.push_back({u, v, w});
        adj[u].push_back({v, id});
        if (!directed) adj[v].push_back({u, id});
    }

    void undirected() const { require(!directed, "requires an undirected graph"); }
    void simple() const {
        std::set<std::pair<int, int>> seen;
        for (auto [u, v, w] : edges) {
            if (!directed && u > v) std::swap(u, v);
            require(u != v && seen.emplace(u, v).second, "requires a simple graph");
        }
    }

    Graph underlying() const {
        Graph result(n);
        for (auto [u, v, w] : edges) result.insert(u, v, w);
        return result;
    }
};

inline Graph read_graph(std::istream& input, int n, int m, bool directed,
                        bool weighted = false, int base = 0) {
    require(m >= 0, "negative edge count");
    Graph g(n, directed);
    g.edges.reserve(m);
    for (int i = 0; i < m; ++i) {
        int u, v;
        Weight w = 1;
        require(static_cast<bool>(input >> u >> v), "missing edge endpoints");
        if (weighted) require(static_cast<bool>(input >> w), "missing edge weight or capacity");
        require(u >= base && v >= base, "vertex out of range");
        g.insert(u - base, v - base, w);
    }
    return g;
}

struct Paths {
    std::vector<Weight> distance;
    std::vector<int> parent, parent_edge;
    std::vector<bool> unbounded;
};

inline Paths dijkstra(const Graph& g, int source, bool check = true) {
    g.vertex(source);
    if (check) for (auto e : g.edges) require(e.w >= 0, "Dijkstra requires nonnegative weights");
    Paths r{std::vector<Weight>(g.n, inf), std::vector<int>(g.n, -1),
            std::vector<int>(g.n, -1), std::vector<bool>(g.n)};
    using Item = std::pair<Weight, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
    q.emplace(0, source);
    r.distance[source] = 0;
    while (!q.empty()) {
        auto [d, u] = q.top();
        q.pop();
        if (d != r.distance[u]) continue;
        for (auto [v, id] : g.adj[u]) {
            Weight candidate = add(d, g.edges[id].w);
            if (candidate >= r.distance[v]) continue;
            r.distance[v] = candidate;
            r.parent[v] = u;
            r.parent_edge[v] = id;
            q.emplace(candidate, v);
        }
    }
    return r;
}

// source == -1 models a new source with one zero-length arc to each vertex.
} // namespace gta

using namespace gta;
using std::cin;
using std::cout;





int main() {
    std::ios::sync_with_stdio(false);
    cin.tie(nullptr);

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
}
