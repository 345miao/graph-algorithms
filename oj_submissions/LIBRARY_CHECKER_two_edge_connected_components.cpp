#define GTA_OJ 2007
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

inline std::vector<std::vector<int>> components(const Graph& g,
                                                const std::vector<bool>& skip = {}) {
    g.undirected();
    std::vector<std::vector<int>> groups;
    std::vector<bool> seen(g.n);
    for (int root = 0; root < g.n; ++root) {
        if (seen[root]) continue;
        auto& group = groups.emplace_back(1, root);
        seen[root] = true;
        for (std::size_t i = 0; i < group.size(); ++i) {
            for (auto [v, id] : g.adj[group[i]]) {
                if (seen[v] || (!skip.empty() && skip[id])) continue;
                seen[v] = true;
                group.push_back(v);
            }
        }
    }
    return groups;
}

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

inline void groups(const std::vector<std::vector<int>>& values, int base = 0) {
    std::cout << values.size() << '\n';
    for (const auto& group : values) {
        std::cout << group.size();
        for (int u : group) std::cout << ' ' << (u + base);
        std::cout << '\n';
    }
}
} // namespace gta

using namespace gta;
using std::cin;
using std::cout;

Graph graph_case(bool directed = false, bool weighted = false, int base = 1) {
    int n, m;
    cin >> n >> m;
    return read_graph(cin, n, m, directed, weighted, base);
}



int main() {
    std::ios::sync_with_stdio(false);
    cin.tie(nullptr);

    const int base = GTA_OJ == 2007 ? 0 : 1;
    auto g = graph_case(false, false, base);
    groups(components(g, lowlink(g, false).bridge), base);
}
