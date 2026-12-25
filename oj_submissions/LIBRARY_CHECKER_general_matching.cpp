#define GTA_OJ 2001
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

    auto g = graph_case(false, false, 0);
    auto m = blossom(g);
    cout << m.edges.size() << '\n';
    for (int id : m.edges) cout << g.edges[id].u << ' ' << g.edges[id].v << '\n';
}
