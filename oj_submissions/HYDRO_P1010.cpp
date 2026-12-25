#define GTA_OJ 1010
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

struct StrongComponents {
    std::vector<int> id;
    std::vector<std::vector<int>> groups;
};

// 7.2-7.3. Frames preserve the return point of each DFS call.

inline StrongComponents tarjan(const Graph& g) {
    StrongComponents r{std::vector<int>(g.n, -1), {}};
    std::vector<int> discovery(g.n, -1), low(g.n), active;
    std::vector<std::pair<int, std::size_t>> frames;
    int time = 0;
    auto enter = [&](int u) {
        discovery[u] = low[u] = time++;
        active.push_back(u);
        frames.emplace_back(u, 0);
    };
    for (int root = 0; root < g.n; ++root) {
        if (discovery[root] >= 0) continue;
        enter(root);
        while (!frames.empty()) {
            auto& [u, i] = frames.back();
            if (i < g.adj[u].size()) {
                int v = g.adj[u][i++].to;
                if (discovery[v] == -1) enter(v);
                else if (r.id[v] == -1) low[u] = std::min(low[u], discovery[v]);
                continue;
            }
            int finished = u;
            if (low[u] == discovery[u]) {
                int id = static_cast<int>(r.groups.size());
                auto& group = r.groups.emplace_back();
                int v;
                do {
                    v = active.back();
                    active.pop_back();
                    r.id[v] = id;
                    group.push_back(v);
                } while (v != u);
            }
            frames.pop_back();
            if (!frames.empty()) {
                int parent = frames.back().first;
                low[parent] = std::min(low[parent], low[finished]);
            }
        }
    }
    std::reverse(r.groups.begin(), r.groups.end());
    for (int i = 0; i < static_cast<int>(r.groups.size()); ++i)
        for (int u : r.groups[i]) r.id[u] = i;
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

    int tests;
    cin >> tests;
    while (tests--) {
        auto scc = tarjan(graph_case(true));
        cout << std::count_if(scc.groups.begin(), scc.groups.end(),
                              [](const auto& group) { return group.size() > 1; }) << '\n';
    }
}
