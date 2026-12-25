#define GTA_OJ 1006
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

struct Matching {
    std::vector<int> mate, edges;
};

inline Matching make_matching(const Graph& g, std::vector<int> mate) {
    Matching result{std::move(mate), {}};
    std::vector<bool> emitted(g.n);
    for (int id = 0; id < g.size(); ++id) {
        auto [u, v, w] = g.edges[id];
        if (result.mate[u] != v || emitted[u]) continue;
        result.edges.push_back(id);
        emitted[u] = emitted[v] = true;
    }
    return result;
}

// 5.1-5.2. An explicit DFS stack records the left vertices on the augmenting path.

inline Matching hopcroft_karp(const Graph& g, const std::vector<int>& part) {
    std::vector<int> mate(g.n, -1), distance(g.n);
    std::vector<std::size_t> next(g.n);
    std::vector<int> left, layer, stack;
    for (int u = 0; u < g.n; ++u) if (part[u] == 0) left.push_back(u);
    while (true) {
        layer.clear();
        std::fill(distance.begin(), distance.end(), -1);
        for (int u : left) {
            if (mate[u] != -1) continue;
            distance[u] = 0;
            layer.push_back(u);
        }
        int end_level = std::numeric_limits<int>::max();
        for (std::size_t i = 0; i < layer.size(); ++i) {
            int u = layer[i];
            if (distance[u] >= end_level) break;
            for (auto a : g.adj[u]) {
                int v = mate[a.to];
                if (v == -1) end_level = distance[u] + 1;
                else if (distance[v] == -1) {
                    distance[v] = distance[u] + 1;
                    layer.push_back(v);
                }
            }
        }
        if (end_level == std::numeric_limits<int>::max()) break;
        std::fill(next.begin(), next.end(), 0);
        for (int root : left) {
            if (mate[root] != -1) continue;
            stack.push_back(root);
            while (!stack.empty()) {
                int u = stack.back();
                auto& i = next[u];
                if (i == g.adj[u].size()) {
                    distance[u] = -1;
                    stack.pop_back();
                    continue;
                }
                int v = g.adj[u][i++].to, other = mate[v];
                if (other == -1 && distance[u] + 1 == end_level) {
                    while (!stack.empty()) {
                        int x = stack.back();
                        stack.pop_back();
                        int previous = mate[x];
                        mate[x] = v;
                        mate[v] = x;
                        distance[x] = -1;
                        v = previous;
                    }
                } else if (other != -1 && distance[other] == distance[u] + 1 &&
                           distance[other] < end_level) {
                    stack.push_back(other);
                }
            }
        }
    }
    return make_matching(g, std::move(mate));
}

// 5.1.2. Odd alternating cycles are contracted to their common base.
} // namespace gta

using namespace gta;
using std::cin;
using std::cout;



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

    int tests = 1;
    if constexpr (GTA_OJ == 1006) cin >> tests;
    while (tests--) {
        std::vector<int> part;
        auto g = bipartite_case(1, part);
        cout << hopcroft_karp(g, part).edges.size() << '\n';
    }
}
