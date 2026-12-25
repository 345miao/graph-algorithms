#define GTA_OJ 1013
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

inline Matching blossom(const Graph& g) {
    g.undirected();
    std::vector<int> mate(g.n, -1), parent(g.n), base(g.n);
    std::vector<bool> queued(g.n), contracted(g.n), ancestors(g.n);

    auto common_base = [&](int a, int b) {
        std::fill(ancestors.begin(), ancestors.end(), false);
        while (true) {
            a = base[a];
            ancestors[a] = true;
            if (mate[a] == -1) break;
            a = parent[mate[a]];
        }
        while (!ancestors[base[b]]) b = parent[mate[base[b]]];
        return base[b];
    };

    auto mark_branch = [&](int u, int center, int child) {
        while (base[u] != center) {
            contracted[base[u]] = contracted[base[mate[u]]] = true;
            parent[u] = child;
            child = mate[u];
            u = parent[child];
        }
    };

    for (int root = 0; root < g.n; ++root) {
        if (mate[root] != -1) continue;
        std::iota(base.begin(), base.end(), 0);
        std::fill(parent.begin(), parent.end(), -1);
        std::fill(queued.begin(), queued.end(), false);
        std::vector<int> queue{root};
        queued[root] = true;
        int end = -1;
        for (std::size_t i = 0; i < queue.size() && end == -1; ++i) {
            int u = queue[i];
            for (auto a : g.adj[u]) {
                int v = a.to;
                if (base[u] == base[v] || mate[u] == v) continue;
                if (v == root || (mate[v] >= 0 && parent[mate[v]] >= 0)) {
                    int center = common_base(u, v);
                    std::fill(contracted.begin(), contracted.end(), false);
                    mark_branch(u, center, v);
                    mark_branch(v, center, u);
                    for (int x = 0; x < g.n; ++x) {
                        if (!contracted[base[x]]) continue;
                        base[x] = center;
                        if (!queued[x]) {
                            queued[x] = true;
                            queue.push_back(x);
                        }
                    }
                } else if (parent[v] == -1) {
                    parent[v] = u;
                    if (mate[v] == -1) {
                        end = v;
                        break;
                    }
                    queued[mate[v]] = true;
                    queue.push_back(mate[v]);
                }
            }
        }
        while (end >= 0) {
            int p = parent[end], next = mate[p];
            mate[p] = end;
            mate[end] = p;
            end = next;
        }
    }
    return make_matching(g, std::move(mate));
}

inline std::optional<std::vector<int>> minimum_edge_cover(const Graph& g) {
    g.undirected();
    for (const auto& adj : g.adj) if (adj.empty()) return std::nullopt;
    auto part = bipartition(g);
    auto matching = part ? hopcroft_karp(g, *part) : blossom(g);
    for (int u = 0; u < g.n; ++u)
        if (matching.mate[u] == -1) matching.edges.push_back(g.adj[u].front().id);
    return matching.edges;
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

    int tests;
    cin >> tests;
    while (tests--) {
        auto g = graph_case();
        auto cover = minimum_edge_cover(g);
        if (!cover) { cout << "-1\n"; continue; }
        cout << cover->size() << '\n';
        for (int id : *cover) cout << g.edges[id].u + 1 << ' ' << g.edges[id].v + 1 << '\n';
    }
}
