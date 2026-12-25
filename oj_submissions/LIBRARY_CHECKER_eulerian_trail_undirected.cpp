#define GTA_OJ 2002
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

template<class T>
inline void line(const std::vector<T>& values, std::ostream& output = std::cout) {
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) output << ' ';
        output << values[i];
    }
    output << '\n';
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
        auto g = graph_case(GTA_OJ == 2003, false, 0);
        auto trail = hierholzer(g);
        cout << (trail ? "Yes\n" : "No\n");
        if (trail) {
            line(trail->vertices);
            line(trail->edges);
        }
    }
}
