#define GTA_OJ 3376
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

struct FlowResult {
    Weight value = 0;
    std::vector<Weight> edge_flow;
    std::vector<bool> source_side;
};

enum class FlowMethod { depth_first, edmonds_karp, dinic };

inline FlowResult max_flow(const Graph& g, int source, int sink,
                           FlowMethod method = FlowMethod::depth_first) {
    require(g.directed && source != sink, "requires a directed network and distinct terminals");
    g.vertex(source);
    g.vertex(sink);
    struct Residual { int to; Weight capacity; };
    std::vector<Residual> arcs;
    std::vector<std::vector<std::size_t>> adj(g.n);
    for (auto [u, v, c] : g.edges) {
        require(c >= 0, "negative capacity");
        adj[u].push_back(arcs.size());
        arcs.push_back({v, c});
        adj[v].push_back(arcs.size());
        arcs.push_back({u, 0});
    }

    FlowResult result;
    auto augment = [&](const std::vector<std::size_t>& path) {
        Weight delta = inf;
        for (auto id : path) delta = std::min(delta, arcs[id].capacity);
        result.value = add(result.value, delta);
        for (auto id : path) {
            arcs[id].capacity -= delta;
            arcs[id ^ 1].capacity += delta;
        }
    };

    if (method == FlowMethod::dinic) {
        std::vector<int> level(g.n);
        while (true) {
            std::fill(level.begin(), level.end(), -1);
            std::vector<int> q{source};
            level[source] = 0;
            for (std::size_t i = 0; i < q.size(); ++i) {
                int u = q[i];
                for (auto id : adj[u]) {
                    auto [v, c] = arcs[id];
                    if (!c || level[v] != -1) continue;
                    level[v] = level[u] + 1;
                    q.push_back(v);
                }
            }
            if (level[sink] < 0) break;

            std::vector<std::size_t> next(g.n);
            std::vector<std::size_t> path;
            int u = source;
            while (true) {
                if (u == sink) {
                    augment(path);
                    path.clear();
                    u = source;
                    continue;
                }
                auto& i = next[u];
                while (i < adj[u].size()) {
                    auto [v, c] = arcs[adj[u][i]];
                    if (c && level[v] == level[u] + 1) break;
                    ++i;
                }
                if (i == adj[u].size()) {
                    if (path.empty()) break;
                    u = arcs[path.back() ^ 1].to;
                    path.pop_back();
                    ++next[u];
                } else {
                    path.push_back(adj[u][i]);
                    u = arcs[path.back()].to;
                }
            }
        }
    } else {
        const auto absent = std::numeric_limits<std::size_t>::max();
        while (true) {
            std::vector<std::size_t> incoming(g.n, absent);
            std::vector<int> todo{source};
            incoming[source] = arcs.size();
            for (std::size_t head = 0; head < todo.size() && incoming[sink] == absent;) {
                int u;
                if (method == FlowMethod::depth_first) {
                    u = todo.back();
                    todo.pop_back();
                } else u = todo[head++];
                for (auto id : adj[u]) {
                    auto [v, c] = arcs[id];
                    if (!c || incoming[v] != absent) continue;
                    incoming[v] = id;
                    todo.push_back(v);
                }
            }
            if (incoming[sink] == absent) break;
            std::vector<std::size_t> path;
            for (int u = sink; u != source; u = arcs[incoming[u] ^ 1].to)
                path.push_back(incoming[u]);
            augment(path);
        }
    }

    result.source_side.resize(g.n);
    result.source_side[source] = true;
    std::vector<int> reachable{source};
    for (std::size_t i = 0; i < reachable.size(); ++i) {
        for (auto id : adj[reachable[i]]) {
            auto [v, c] = arcs[id];
            if (!c || result.source_side[v]) continue;
            result.source_side[v] = true;
            reachable.push_back(v);
        }
    }
    for (std::size_t id = 1; id < arcs.size(); id += 2)
        result.edge_flow.push_back(arcs[id].capacity);
    return result;
}

// 4.2.2. Edge cuts can be found with a fixed source. Vertex cuts use split vertices.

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
} // namespace gta

using namespace gta;
using std::cin;
using std::cout;





int main() {
    std::ios::sync_with_stdio(false);
    cin.tie(nullptr);

    int n, m, s, t;
    cin >> n >> m >> s >> t;
    auto g = read_graph(cin, n, m, true, true, 1);
    cout << max_flow(g, s - 1, t - 1, FlowMethod::dinic).value << '\n';
}
