#define GTA_OJ 1003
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

struct Block {
    std::vector<int> vertices, edges;
};

struct Lowlink {
    std::vector<int> discovery, low;
    std::vector<bool> cut, bridge;
    std::vector<std::pair<int, int>> orientation;
    std::vector<Block> blocks;
    int component_count = 0;
};

// 2.2 / 4.1. Parent edge IDs distinguish parallel copies.

inline Lowlink lowlink(const Graph& g, bool collect_blocks = true) {
    g.undirected();
    Lowlink r;
    r.discovery.assign(g.n, -1);
    r.low.resize(g.n);
    r.cut.resize(g.n);
    r.bridge.resize(g.size());
    r.orientation.assign(g.size(), {-1, -1});
    std::vector<int> pending, vertex_mark(g.n, -1);
    struct Frame { int u, parent_edge, children; std::size_t next; };
    std::vector<Frame> stack;
    int clock = 0;
    auto push = [&](int u, int id) {
        r.discovery[u] = r.low[u] = clock++;
        stack.push_back({u, id, 0, 0});
    };
    auto block = [&](int stop) {
        const int number = static_cast<int>(r.blocks.size());
        auto& b = r.blocks.emplace_back();
        int id;
        do {
            id = pending.back();
            pending.pop_back();
            b.edges.push_back(id);
            for (int v : {g.edges[id].u, g.edges[id].v}) {
                if (vertex_mark[v] == number) continue;
                vertex_mark[v] = number;
                b.vertices.push_back(v);
            }
        } while (id != stop);
    };
    for (int root = 0; root < g.n; ++root) {
        if (r.discovery[root] >= 0) continue;
        ++r.component_count;
        push(root, -1);
        while (!stack.empty()) {
            auto& f = stack.back();
            int u = f.u;
            if (f.next < g.adj[u].size()) {
                auto [v, id] = g.adj[u][f.next++];
                if (r.orientation[id].first >= 0) continue;
                r.orientation[id] = {u, v};
                if (v == u) continue;
                if (collect_blocks) pending.push_back(id);
                if (r.discovery[v] == -1) {
                    ++f.children;
                    push(v, id);
                } else {
                    r.low[u] = std::min(r.low[u], r.discovery[v]);
                }
                continue;
            }

            Frame done = f;
            stack.pop_back();
            if (stack.empty()) {
                r.cut[u] = done.children > 1;
                if (collect_blocks && done.children == 0) r.blocks.push_back({{u}, {}});
                continue;
            }
            int p = stack.back().u;
            r.low[p] = std::min(r.low[p], r.low[u]);
            if (r.low[u] > r.discovery[p]) r.bridge[done.parent_edge] = true;
            if (r.low[u] >= r.discovery[p]) {
                if (stack.back().parent_edge != -1) r.cut[p] = true;
                if (collect_blocks) block(done.parent_edge);
            }
        }
    }
    return r;
}

inline std::optional<std::vector<int>> bipartition(const Graph& g) {
    g.undirected();
    std::vector<int> part(g.n, -1), stack;
    for (int u = 0; u < g.n; ++u) {
        if (part[u] >= 0) continue;
        part[u] = 0;
        stack.push_back(u);
        while (!stack.empty()) {
            int v = stack.back();
            stack.pop_back();
            for (auto [w, id] : g.adj[v]) {
                if (part[w] == part[v]) return std::nullopt;
                if (part[w] >= 0) continue;
                part[w] = 1 - part[v];
                stack.push_back(w);
            }
        }
    }
    return part;
}

struct Trail { std::vector<int> vertices, edges; };

inline std::optional<int> euler_start(const Graph& g, int preferred) {
    if (preferred != -1) g.vertex(preferred);
    std::vector<int> balance(g.n);
    if (g.directed) for (auto [u, v, w] : g.edges) { ++balance[u]; --balance[v]; }
    int positive = -1, negative = -1, fallback = -1;
    for (int u = 0; u < g.n; ++u) {
        if (!g.adj[u].empty() && fallback == -1) fallback = u;
        int d = g.directed ? balance[u] : static_cast<int>(g.adj[u].size() % 2);
        if (!d) continue;
        if (!g.directed) {
            if (positive == -1) positive = u;
            else if (negative == -1) negative = u;
            else return std::nullopt;
        } else if (d == 1 && positive == -1) positive = u;
        else if (d == -1 && negative == -1) negative = u;
        else return std::nullopt;
    }
    if ((positive == -1) != (negative == -1)) return std::nullopt;
    if (!g.size()) return preferred != -1 ? preferred : (g.n ? 0 : -1);
    if (preferred == -1) return positive != -1 ? positive : fallback;
    if (positive != -1 && preferred != positive && (g.directed || preferred != negative))
        return std::nullopt;
    if (g.adj[preferred].empty()) return std::nullopt;
    return preferred;
}

inline std::optional<Trail> hierholzer(const Graph& g, int preferred = -1) {
    auto start = euler_start(g, preferred);
    if (!start) return std::nullopt;
    Trail result;
    if (*start == -1) return result;
    std::vector<bool> used(g.size());
    std::vector<std::size_t> next(g.n);
    std::vector<std::pair<int, int>> stack{{*start, -1}};
    while (!stack.empty()) {
        auto [u, incoming] = stack.back();
        auto& i = next[u];
        if (i == g.adj[u].size()) {
            result.vertices.push_back(u);
            if (incoming >= 0) result.edges.push_back(incoming);
            stack.pop_back();
            continue;
        }
        auto [v, id] = g.adj[u][i++];
        if (used[id]) continue;
        used[id] = true;
        stack.emplace_back(v, id);
    }
    if (static_cast<int>(result.edges.size()) != g.size()) return std::nullopt;
    std::reverse(result.vertices.begin(), result.vertices.end());
    std::reverse(result.edges.begin(), result.edges.end());
    return result;
}

inline std::vector<int> indices(const std::vector<bool>& flags) {
    std::vector<int> result;
    for (int i = 0; i < static_cast<int>(flags.size()); ++i)
        if (flags[i]) result.push_back(i);
    return result;
}
} // namespace gta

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
