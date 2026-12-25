#define GTA_OJ 2005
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

struct Trail { std::vector<int> vertices, edges; };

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

inline int maximum_degree(const Graph& g) {
    int degree = 0;
    for (const auto& adj : g.adj) degree = std::max(degree, static_cast<int>(adj.size()));
    return degree;
}

// 9.3. Odd endpoints first, then consume the remaining even components.

inline std::vector<Trail> euler_partition(const Graph& g) {
    g.undirected();
    std::vector<Trail> trails;
    std::vector<bool> used(g.size());
    std::vector<std::size_t> next(g.n);
    std::vector<int> degree(g.n);
    for (int u = 0; u < g.n; ++u) degree[u] = static_cast<int>(g.adj[u].size());
    auto walk = [&](int u) {
        auto& trail = trails.emplace_back();
        trail.vertices.push_back(u);
        while (degree[u]) {
            auto& i = next[u];
            while (used[g.adj[u][i].id]) ++i;
            auto [v, id] = g.adj[u][i++];
            used[id] = true;
            --degree[u];
            --degree[v];
            trail.edges.push_back(id);
            trail.vertices.push_back(v);
            u = v;
        }
    };
    for (int u = 0; u < g.n; ++u) if (degree[u] % 2) walk(u);
    for (int u = 0; u < g.n; ++u) while (degree[u]) walk(u);
    return trails;
}

// 9.2. Combine matchings that saturate the maximum-degree vertices on each side.

inline std::vector<int> max_degree_matching(const Graph& g, const std::vector<int>& part) {
    int delta = maximum_degree(g);
    if (!delta) return {};
    std::vector<bool> required(g.n);
    for (int u = 0; u < g.n; ++u) required[u] = static_cast<int>(g.adj[u].size()) == delta;
    std::vector<int> flags(g.size());
    for (int side = 0; side < 2; ++side) {
        Graph restricted(g.n);
        std::vector<int> original;
        for (int id = 0; id < g.size(); ++id) {
            auto [u, v, w] = g.edges[id];
            if (!required[part[u] == side ? u : v]) continue;
            restricted.insert(u, v);
            original.push_back(id);
        }
        for (int id : hopcroft_karp(restricted, part).edges) flags[original[id]] |= 1 << side;
    }

    std::vector<int> result;
    Graph alternating(g.n);
    std::vector<int> original;
    for (int id = 0; id < g.size(); ++id) {
        if (flags[id] == 3) result.push_back(id);
        else if (flags[id]) {
            auto [u, v, w] = g.edges[id];
            alternating.insert(u, v);
            original.push_back(id);
        }
    }
    for (const auto& trail : euler_partition(alternating)) {
        int choice = flags[original[trail.edges.front()]];
        for (int u : {trail.vertices.front(), trail.vertices.back()}) {
            if (required[u] && alternating.adj[u].size() == 1)
                choice = flags[original[alternating.adj[u].front().id]];
        }
        for (int id : trail.edges)
            if (flags[original[id]] == choice) result.push_back(original[id]);
    }
    return result;
}

inline std::vector<int> bipartite_edge_coloring(const Graph& g, const std::vector<int>& part) {
    std::vector<int> colors(g.size());
    int next_color = 0;
    std::vector<int> ids(g.size());
    std::iota(ids.begin(), ids.end(), 0);
    auto color = [&](auto&& self, const Graph& sub, const std::vector<int>& original,
                     const std::vector<int>& sides) -> void {
        int delta = maximum_degree(sub);
        if (!delta) return;
        if (delta == 1) {
            ++next_color;
            for (int id : original) colors[id] = next_color;
            return;
        }
        std::vector<bool> removed(sub.size());
        if (delta % 2) {
            ++next_color;
            for (int id : max_degree_matching(sub, sides)) {
                removed[id] = true;
                colors[original[id]] = next_color;
            }
        }
        Graph remainder(sub.n);
        std::vector<int> remainder_ids;
        for (int id = 0; id < sub.size(); ++id) {
            if (removed[id]) continue;
            auto [u, v, w] = sub.edges[id];
            remainder.insert(u, v);
            remainder_ids.push_back(original[id]);
        }
        std::vector<int> half_edges[2];
        for (const auto& trail : euler_partition(remainder)) {
            int side = 0;
            for (int id : trail.edges) {
                half_edges[side].push_back(id);
                side ^= 1;
            }
        }
        for (const auto& half : half_edges) {
            if (half.empty()) continue;
            std::vector<int> index(sub.n, -1), labels, half_ids;
            for (int id : half) {
                auto [u, v, w] = remainder.edges[id];
                for (int x : {u, v}) {
                    if (index[x] != -1) continue;
                    index[x] = static_cast<int>(labels.size());
                    labels.push_back(sides[x]);
                }
            }
            Graph child(static_cast<int>(labels.size()));
            for (int id : half) {
                auto [u, v, w] = remainder.edges[id];
                child.insert(index[u], index[v]);
                half_ids.push_back(remainder_ids[id]);
            }
            self(self, child, half_ids, labels);
        }
    };
    color(color, g, ids, part);
    return colors;
}

// 9.4. Rotate a maximal fan after reversing one two-color alternating path.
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

    std::vector<int> part;
    auto g = bipartite_case(0, part);
    auto colors = bipartite_edge_coloring(g, part);
    cout << maximum_degree(g) << '\n';
    for (int c : colors) cout << c - 1 << '\n';
}
