// Edit these two defaults before submitting the entire file.
#ifndef OJ
#define OJ HYDRO
#endif
#ifndef PROBLEM
#define PROBLEM P1005
#endif

// Supported OJ / PROBLEM pairs:
// HYDRO: P1003, P1005, P1006, P1007, P1008, P1010, P1013, P1015
// LUOGU: P3366, P3376, P3386, P3388, P4779, P5905, P8435, P8436
// LIBRARY_CHECKER: general_matching, eulerian_trail_undirected, eulerian_trail_directed, scc, bipartite_edge_coloring, biconnected_components, two_edge_connected_components, minimum_spanning_tree, general_weighted_matching
// UVA: 10296

#define GTA_ID_HYDRO_P1003 1003
#define GTA_ID_HYDRO_P1005 1005
#define GTA_ID_HYDRO_P1006 1006
#define GTA_ID_HYDRO_P1007 1007
#define GTA_ID_HYDRO_P1008 1008
#define GTA_ID_HYDRO_P1010 1010
#define GTA_ID_HYDRO_P1013 1013
#define GTA_ID_HYDRO_P1015 1015
#define GTA_ID_LUOGU_P3366 3366
#define GTA_ID_LUOGU_P3376 3376
#define GTA_ID_LUOGU_P3386 3386
#define GTA_ID_LUOGU_P3388 3388
#define GTA_ID_LUOGU_P4779 4779
#define GTA_ID_LUOGU_P5905 5905
#define GTA_ID_LUOGU_P8435 8435
#define GTA_ID_LUOGU_P8436 8436
#define GTA_ID_LIBRARY_CHECKER_general_matching 2001
#define GTA_ID_LIBRARY_CHECKER_eulerian_trail_undirected 2002
#define GTA_ID_LIBRARY_CHECKER_eulerian_trail_directed 2003
#define GTA_ID_LIBRARY_CHECKER_scc 2004
#define GTA_ID_LIBRARY_CHECKER_bipartite_edge_coloring 2005
#define GTA_ID_LIBRARY_CHECKER_biconnected_components 2006
#define GTA_ID_LIBRARY_CHECKER_two_edge_connected_components 2007
#define GTA_ID_LIBRARY_CHECKER_minimum_spanning_tree 2008
#define GTA_ID_LIBRARY_CHECKER_general_weighted_matching 2009
#define GTA_ID_UVA_10296 10296
#define GTA_SELECT_IMPL(oj, problem) GTA_ID_##oj##_##problem
#define GTA_SELECT(oj, problem) GTA_SELECT_IMPL(oj, problem)
#define GTA_OJ GTA_SELECT(OJ, PROBLEM)
#if GTA_OJ == 0
#error "Unknown OJ and PROBLEM combination. See the supported pairs above."
#endif

// oj/submit.cpp

// src/directed.hpp

// src/graph.hpp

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

inline std::vector<std::vector<Weight>> matrix(const Graph& g, bool distances) {
    std::vector<std::vector<Weight>> a(g.n, std::vector<Weight>(g.n, distances ? inf : 0));
    if (distances) for (int u = 0; u < g.n; ++u) a[u][u] = 0;
    for (int u = 0; u < g.n; ++u) {
        for (auto [v, id] : g.adj[u]) {
            if (distances) a[u][v] = std::min(a[u][v], g.edges[id].w);
            else ++a[u][v];
        }
    }
    return a;
}

// Vertex labels are shared, and each input vertex set is a prefix of the integers.
inline Graph set_operation(const Graph& a, const Graph& b, const std::string& op) {
    a.simple();
    b.simple();
    require(a.directed == b.directed, "incompatible graph types");
    int n = a.n;
    if (op == "intersection") n = std::min(a.n, b.n);
    if (op == "union" || op == "xor") n = std::max(a.n, b.n);
    Graph result(n, a.directed);
    std::map<std::pair<int, int>, int> membership;
    auto mark = [&](const Graph& g, int bit) {
        for (auto [u, v, w] : g.edges) {
            if (!g.directed && u > v) std::swap(u, v);
            membership[{u, v}] |= bit;
        }
    };
    mark(a, 1);
    mark(b, 2);
    if (op == "complement") {
        for (int u = 0; u < a.n; ++u)
            for (int v = a.directed ? 0 : u + 1; v < a.n; ++v)
                if (u != v && !membership.count({u, v})) result.insert(u, v);
        return result;
    }
    for (auto [ends, mask] : membership)
        if (op == "union" || (op == "intersection" && mask == 3) ||
            (op == "difference" && mask == 1) || (op == "xor" && mask != 3))
            result.insert(ends.first, ends.second);
    return result;
}

class DisjointSets {
    std::vector<int> parent, sizes;
public:
    explicit DisjointSets(int n) : parent(n), sizes(n, 1) {
        std::iota(parent.begin(), parent.end(), 0);
    }

    int find(int u) {
        while (u != parent[u]) {
            parent[u] = parent[parent[u]];
            u = parent[u];
        }
        return u;
    }

    bool join(int u, int v) {
        u = find(u);
        v = find(v);
        if (u == v) return false;
        if (sizes[u] < sizes[v]) std::swap(u, v);
        parent[v] = u;
        sizes[u] += sizes[v];
        return true;
    }
};

struct Traversal {
    std::vector<int> order, parent, distance;
};

inline Traversal traverse(const Graph& g, int start, bool breadth_first) {
    g.vertex(start);
    Traversal result{{start}, std::vector<int>(g.n, -1), std::vector<int>(g.n, -1)};
    result.distance[start] = 0;
    auto discover = [&](int u, int v) {
        if (result.distance[v] != -1) return false;
        result.distance[v] = result.distance[u] + 1;
        result.parent[v] = u;
        result.order.push_back(v);
        return true;
    };

    if (breadth_first) {
        for (std::size_t i = 0; i < result.order.size(); ++i) {
            int u = result.order[i];
            for (auto [v, id] : g.adj[u]) discover(u, v);
        }
    } else {
        std::vector<std::pair<int, std::size_t>> stack{{start, 0}};
        while (!stack.empty()) {
            auto& [u, next] = stack.back();
            if (next == g.adj[u].size()) {
                stack.pop_back();
                continue;
            }
            int v = g.adj[u][next++].to;
            if (discover(u, v)) stack.emplace_back(v, 0);
        }
    }
    return result;
}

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

inline bool forest(const Graph& g) {
    g.undirected();
    DisjointSets sets(g.n);
    for (auto [u, v, w] : g.edges)
        if (!sets.join(u, v)) return false;
    return true;
}

// 3.1 DFSBpt. Colors 0 and 1 describe a bipartition.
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

inline std::optional<Trail> fleury(const Graph& g, int preferred = -1) {
    g.undirected();
    auto start = euler_start(g, preferred);
    if (!start) return std::nullopt;
    Trail result;
    if (*start == -1) return result;
    int u = *start;
    result.vertices.push_back(u);
    std::vector<bool> used(g.size());
    for (int step = 0; step < g.size(); ++step) {
        Graph remaining(g.n);
        std::vector<int> original;
        for (int id = 0; id < g.size(); ++id) {
            if (used[id]) continue;
            auto [a, b, w] = g.edges[id];
            remaining.insert(a, b);
            original.push_back(id);
        }
        if (remaining.adj[u].empty()) return std::nullopt;
        auto cut = lowlink(remaining, false);
        Arc chosen = remaining.adj[u].front();
        for (auto a : remaining.adj[u]) {
            if (cut.bridge[a.id]) continue;
            chosen = a;
            break;
        }
        int id = original[chosen.id];
        used[id] = true;
        u = chosen.to;
        result.edges.push_back(id);
        result.vertices.push_back(u);
    }
    return result;
}
} // namespace gta

namespace gta {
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

inline Graph condensation(const Graph& g, const StrongComponents& scc) {
    Graph dag(static_cast<int>(scc.groups.size()), true);
    std::vector<int> seen(dag.n, -1);
    for (int i = 0; i < dag.n; ++i) {
        for (int u : scc.groups[i]) {
            for (auto [v, id] : g.adj[u]) {
                int j = scc.id[v];
                if (i == j || seen[j] == i) continue;
                seen[j] = i;
                dag.insert(i, j);
            }
        }
    }
    return dag;
}

inline std::optional<std::vector<std::pair<int, int>>> strong_orientation(const Graph& g) {
    auto r = lowlink(g, false);
    if (r.component_count != 1 || std::any_of(r.bridge.begin(), r.bridge.end(),
                                               [](bool b) { return b; })) return std::nullopt;
    return r.orientation;
}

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
inline std::pair<Weight, Weight> connectivity(const Graph& g, bool vertices, bool edges) {
    g.undirected();
    if (g.n < 2 || components(g).size() != 1) return {0, 0};
    Weight vertex_cut = g.n - 1, edge_cut = inf;
    if (edges) {
        Graph network(g.n, true);
        for (auto [u, v, w] : g.edges) {
            if (u == v) continue;
            network.insert(u, v);
            network.insert(v, u);
        }
        for (int t = 1; t < g.n; ++t)
            edge_cut = std::min(edge_cut, max_flow(network, 0, t, FlowMethod::dinic).value);
    }
    if (vertices) {
        require(g.n <= std::numeric_limits<int>::max() / 2, "too many split vertices");
        Graph split(2 * g.n, true);
        for (int u = 0; u < g.n; ++u) split.insert(2*u, 2*u+1);
        for (auto [u, v, w] : g.edges) {
            if (u == v) continue;
            split.insert(2*u+1, 2*v, g.n);
            split.insert(2*v+1, 2*u, g.n);
        }
        std::vector<bool> adjacent(g.n);
        for (int s = 0; s < g.n && vertex_cut > 1; ++s) {
            std::fill(adjacent.begin(), adjacent.end(), false);
            for (auto a : g.adj[s]) adjacent[a.to] = true;
            for (int t = s + 1; t < g.n && vertex_cut > 1; ++t)
                if (!adjacent[t])
                    vertex_cut = std::min(vertex_cut,
                        max_flow(split, 2*s+1, 2*t, FlowMethod::dinic).value);
        }
    }
    return {vertex_cut, edge_cut};
}
} // namespace gta
// src/io.hpp


namespace gta {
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

inline void distances(const std::vector<Weight>& row) {
    for (std::size_t i = 0; i < row.size(); ++i) {
        if (i) std::cout << ' ';
        if (row[i] == inf) std::cout << "INF";
        else if (row[i] == -inf) std::cout << "-INF";
        else std::cout << row[i];
    }
    std::cout << '\n';
}

inline std::vector<int> indices(const std::vector<bool>& flags) {
    std::vector<int> result;
    for (int i = 0; i < static_cast<int>(flags.size()); ++i)
        if (flags[i]) result.push_back(i);
    return result;
}

inline void groups(const std::vector<std::vector<int>>& values, int base = 0) {
    std::cout << values.size() << '\n';
    for (const auto& group : values) {
        std::cout << group.size();
        for (int u : group) std::cout << ' ' << (u + base);
        std::cout << '\n';
    }
}

inline void write_graph(const Graph& g) {
    std::cout << g.n << ' ' << g.size() << '\n';
    for (auto [u, v, w] : g.edges) std::cout << u << ' ' << v << ' ' << w << '\n';
}
} // namespace gta
// src/matching.hpp


namespace gta {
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
inline Matching hungarian(const Graph& g, const std::vector<int>& part) {
    std::vector<int> mate(g.n, -1), seen(g.n, -1);
    for (int root = 0; root < g.n; ++root) {
        if (part[root] != 0 || mate[root] >= 0) continue;
        std::vector<std::pair<int, std::size_t>> stack{{root, 0}};
        seen[root] = root;
        while (!stack.empty()) {
            auto& [u, i] = stack.back();
            if (i == g.adj[u].size()) {
                stack.pop_back();
                continue;
            }
            int v = g.adj[u][i++].to, other = mate[v];
            if (other == -1) {
                while (!stack.empty()) {
                    int left = stack.back().first;
                    stack.pop_back();
                    int previous = mate[left];
                    mate[left] = v;
                    mate[v] = left;
                    v = previous;
                }
            } else if (seen[other] != root) {
                seen[other] = root;
                stack.emplace_back(other, 0);
            }
        }
    }
    return make_matching(g, std::move(mate));
}

// 5.3-5.5. BFS builds shortest alternating layers, DFS packs disjoint paths.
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
} // namespace gta
// src/weighted_matching.hpp


namespace gta {
// Integer primal-dual Edmonds matching. Indices 1..n are original vertices;
// later indices name contracted odd cycles. Index 0 is the sentinel.
class WeightedBlossom {
    struct Link { int source = 0, target = 0; Weight weight = 0; };
    enum Label { unseen = -1, outer, inner };

    int n, last;
    std::vector<std::vector<Link>> link;
    std::vector<std::vector<int>> ring, member;
    std::vector<Weight> dual;
    std::vector<int> top, mate, parent, best, mark;
    std::vector<Label> label;
    std::queue<int> queue;
    int timestamp = 0;

    Weight slack(const Link& e) const {
        return dual[e.source] + dual[e.target] - 2 * e.weight;
    }

    void offer(int vertex, int node) {
        if (best[node] == 0 || slack(link[vertex][node]) < slack(link[best[node]][node]))
            best[node] = vertex;
    }

    void refresh(int node) {
        best[node] = 0;
        for (int v = 1; v <= n; ++v)
            if (link[v][node].weight && top[v] != node && label[top[v]] == outer)
                offer(v, node);
    }

    void enqueue(int node) {
        if (node <= n) queue.push(node);
        else for (int child : ring[node]) enqueue(child);
    }

    void set_top(int node, int ancestor) {
        top[node] = ancestor;
        if (node > n) for (int child : ring[node]) set_top(child, ancestor);
    }

    int even_position(int node, int child) {
        auto& cycle = ring[node];
        int index = static_cast<int>(std::find(cycle.begin(), cycle.end(), child) - cycle.begin());
        if (!(index % 2)) return index;
        std::reverse(cycle.begin() + 1, cycle.end());
        return static_cast<int>(cycle.size()) - index;
    }

    // Set the match across the specified edge, exposing its endpoint inside odd cycles.
    void assign_mate(int node, int destination) {
        const auto e = link[node][destination];
        mate[node] = e.target;
        if (node <= n) return;
        int child = member[node][e.source];
        int position = even_position(node, child);
        auto& cycle = ring[node];
        for (int i = 0; i < position; ++i)
            assign_mate(cycle[i], cycle[i ^ 1]);
        assign_mate(child, destination);
        std::rotate(cycle.begin(), cycle.begin() + position, cycle.end());
    }

    void flip_toward_root(int u, int v) {
        while (true) {
            int former = top[mate[u]];
            assign_mate(u, v);
            if (!former) return;
            int above = top[parent[former]];
            assign_mate(former, above);
            u = above;
            v = former;
        }
    }

    int shared_base(int u, int v) {
        ++timestamp;
        while (u || v) {
            if (u) {
                if (mark[u] == timestamp) return u;
                mark[u] = timestamp;
                u = top[mate[u]];
                if (u) u = top[parent[u]];
            }
            std::swap(u, v);
        }
        return 0;
    }

    void contract(int u, int base, int v) {
        int b = n + 1;
        while (b <= last && top[b]) ++b;
        last = std::max(last, b);
        dual[b] = 0;
        label[b] = outer;
        mate[b] = mate[base];
        ring[b] = {base};
        auto append_branch = [&](int node) {
            while (node != base) {
                int paired = top[mate[node]];
                ring[b].push_back(node);
                ring[b].push_back(paired);
                enqueue(paired);
                node = top[parent[paired]];
            }
        };
        append_branch(u);
        std::reverse(ring[b].begin() + 1, ring[b].end());
        append_branch(v);
        set_top(b, b);

        for (int x = 1; x <= last; ++x) link[b][x] = link[x][b] = {};
        std::fill(member[b].begin(), member[b].end(), 0);
        for (int child : ring[b]) {
            for (int x = 1; x <= last; ++x) {
                auto e = link[child][x];
                if (!e.weight || (link[b][x].weight && slack(link[b][x]) <= slack(e))) continue;
                link[b][x] = e;
                link[x][b] = link[x][child];
            }
            for (int x = 1; x <= n; ++x)
                if (member[child][x]) member[b][x] = child;
        }
        refresh(b);
    }

    void expand(int b) {
        auto& cycle = ring[b];
        for (int child : cycle) set_top(child, child);
        int entry = member[b][link[b][parent[b]].source];
        int position = even_position(b, entry);
        for (int i = 0; i < position; i += 2) {
            int odd = cycle[i], even = cycle[i + 1];
            parent[odd] = link[even][odd].source;
            label[odd] = inner;
            label[even] = outer;
            best[odd] = 0;
            refresh(even);
            enqueue(even);
        }
        label[entry] = inner;
        parent[entry] = parent[b];
        for (int i = position + 1; i < static_cast<int>(cycle.size()); ++i) {
            label[cycle[i]] = unseen;
            refresh(cycle[i]);
        }
        top[b] = 0;
    }

    bool handle_tight(const Link& e) {
        int u = top[e.source], v = top[e.target];
        if (label[v] == unseen) {
            parent[v] = e.source;
            label[v] = inner;
            int paired = top[mate[v]];
            best[v] = best[paired] = 0;
            label[paired] = outer;
            enqueue(paired);
        } else if (label[v] == outer) {
            int base = shared_base(u, v);
            if (base) contract(u, base, v);
            else {
                flip_toward_root(u, v);
                flip_toward_root(v, u);
                return true;
            }
        }
        return false;
    }

    bool augment_once() {
        std::fill(label.begin(), label.end(), unseen);
        std::fill(best.begin(), best.end(), 0);
        queue = {};
        for (int u = 1; u <= last; ++u) {
            if (top[u] != u || mate[u]) continue;
            parent[u] = 0;
            label[u] = outer;
            enqueue(u);
        }
        if (queue.empty()) return false;

        while (true) {
            while (!queue.empty()) {
                int u = queue.front();
                queue.pop();
                if (label[top[u]] != outer) continue;
                for (int v = 1; v <= n; ++v) {
                    const auto e = link[u][v];
                    if (!e.weight || top[u] == top[v]) continue;
                    if (slack(e) == 0) {
                        if (handle_tight(e)) return true;
                    } else offer(u, top[v]);
                }
            }

            // A dual step makes an edge tight, expands an inner blossom, or
            // gives a free leaf a zero dual, which certifies optimal weight.
            Weight change = inf;
            for (int b = n + 1; b <= last; ++b)
                if (top[b] == b && label[b] == inner) change = std::min(change, dual[b] / 2);
            for (int x = 1; x <= last; ++x) {
                if (top[x] != x || !best[x]) continue;
                Weight gap = slack(link[best[x]][x]);
                if (label[x] == unseen) change = std::min(change, gap);
                if (label[x] == outer) change = std::min(change, gap / 2);
            }
            for (int u = 1; u <= n; ++u) {
                if (label[top[u]] == outer) {
                    if (dual[u] <= change) return false;
                    dual[u] -= change;
                } else if (label[top[u]] == inner) dual[u] += change;
            }
            for (int b = n + 1; b <= last; ++b) {
                if (top[b] != b) continue;
                if (label[b] == outer) dual[b] += 2 * change;
                if (label[b] == inner) dual[b] -= 2 * change;
            }

            for (int x = 1; x <= last; ++x)
                if (top[x] == x && best[x] && top[best[x]] != x &&
                    slack(link[best[x]][x]) == 0 && handle_tight(link[best[x]][x]))
                    return true;
            for (int b = n + 1; b <= last; ++b)
                if (top[b] == b && label[b] == inner && dual[b] == 0) expand(b);
        }
    }

    static int table_size(const Graph& g) {
        g.undirected();
        require(g.n < std::numeric_limits<int>::max() / 2, "too many weighted matching vertices");
        Weight limit = inf / (16 * (static_cast<Weight>(g.n) + 1));
        for (auto e : g.edges)
            require(e.w <= limit, "edge weight exceeds weighted blossom numeric range");
        return 2 * g.n + 1;
    }

public:
    explicit WeightedBlossom(const Graph& g)
        : n(g.n), last(n), link(table_size(g), std::vector<Link>(2LL * n + 1)),
          ring(link.size()), member(link.size(), std::vector<int>(n + 1)),
          dual(link.size()), top(link.size()), mate(link.size()), parent(link.size()),
          best(link.size()), mark(link.size()), label(link.size(), unseen) {
        Weight maximum = 0;
        for (auto [u, v, w] : g.edges) {
            if (u == v || w <= link[u+1][v+1].weight) continue;
            ++u;
            ++v;
            link[u][v] = {u, v, w};
            link[v][u] = {v, u, w};
            maximum = std::max(maximum, w);
        }
        for (int u = 1; u <= n; ++u) {
            dual[u] = maximum;
            top[u] = member[u][u] = u;
        }
    }

    std::vector<int> solve() {
        while (augment_once()) {}
        std::vector<int> result(n);
        for (int u = 1; u <= n; ++u) result[u - 1] = mate[u] - 1;
        return result;
    }
};

struct WeightedMatching {
    Weight weight = 0;
    std::vector<int> edges;
};

inline WeightedMatching weighted_blossom(const Graph& g) {
    auto mate = WeightedBlossom(g).solve();
    std::vector<int> chosen(g.n, -1);
    for (int id = 0; id < g.size(); ++id) {
        auto [u, v, w] = g.edges[id];
        if (mate[u] == v && (chosen[u] == -1 || w > g.edges[chosen[u]].w))
            chosen[u] = chosen[v] = id;
    }
    WeightedMatching result;
    for (int u = 0; u < g.n; ++u) {
        if (mate[u] <= u) continue;
        int id = chosen[u];
        result.edges.push_back(id);
        result.weight = add(result.weight, g.edges[id].w);
    }
    return result;
}
} // namespace gta
// src/planar.hpp


namespace gta {
using Face = std::vector<int>;

// 10.1. Each nontrivial block maintains its own facial boundary cycles.
inline std::optional<std::vector<Face>> dmp_block(const Graph& g) {
    if (g.n <= 2) return std::vector<Face>{};
    if (g.size() > 3LL * g.n - 6) return std::nullopt;

    std::vector<int> parent(g.n, -1), parent_edge(g.n, -1);
    std::vector<bool> in_vertex(g.n), in_edge(g.size());
    std::vector<int> cycle;
    {
        std::vector<std::pair<int, std::size_t>> stack{{0, 0}};
        parent[0] = 0;
        while (cycle.empty() && !stack.empty()) {
            auto& [u, i] = stack.back();
            if (i == g.adj[u].size()) {
                stack.pop_back();
                continue;
            }
            auto [v, id] = g.adj[u][i++];
            if (id == parent_edge[u]) continue;
            if (parent[v] == -1) {
                parent[v] = u;
                parent_edge[v] = id;
                stack.emplace_back(v, 0);
                continue;
            }
            // The first non-tree edge in undirected DFS reaches an active ancestor.
            in_edge[id] = true;
            for (int x = u; x != v; x = parent[x]) {
                cycle.push_back(x);
                in_edge[parent_edge[x]] = true;
            }
            cycle.push_back(v);
        }
    }

    std::vector<Face> faces{cycle, Face(cycle.rbegin(), cycle.rend())};
    for (int u : cycle) in_vertex[u] = true;
    int remaining = g.size() - static_cast<int>(cycle.size());
    std::vector<int> stamp(g.n, -1);
    std::vector<std::vector<int>> at(g.n);
    while (remaining) {
        struct Fragment { std::vector<int> attachments; int chord = -1; int root = -1; };
        std::vector<Fragment> fragments;
        for (int id = 0; id < g.size(); ++id) {
            auto [u, v, w] = g.edges[id];
            if (!in_edge[id] && in_vertex[u] && in_vertex[v])
                fragments.push_back({{u, v}, id});
        }
        std::vector<int> component(g.n, -1);
        std::fill(stamp.begin(), stamp.end(), -1);
        for (int root = 0; root < g.n; ++root) {
            if (in_vertex[root] || component[root] != -1) continue;
            auto& f = fragments.emplace_back();
            f.root = root;
            std::vector<int> q{root};
            component[root] = root;
            for (std::size_t i = 0; i < q.size(); ++i) {
                for (auto [v, id] : g.adj[q[i]]) {
                    if (in_vertex[v]) {
                        if (stamp[v] != root) {
                            stamp[v] = root;
                            f.attachments.push_back(v);
                        }
                    } else if (component[v] == -1) {
                        component[v] = root;
                        q.push_back(v);
                    }
                }
            }
        }

        // Use the least frequent attachment as the candidate-face index.
        // A forced fragment can be processed immediately. An unplaceable
        // disjoint fragment stays unplaceable after this face is split.
        for (auto& row : at) row.clear();
        for (int j = 0; j < static_cast<int>(faces.size()); ++j)
            for (int u : faces[j]) at[u].push_back(j);
        int chosen = -1, side = -1;
        for (int i = 0; i < static_cast<int>(fragments.size()); ++i) {
            const auto& a = fragments[i].attachments;
            if (a.size() < 2) throw std::logic_error("DMP requires a biconnected block");
            int anchor = *std::min_element(a.begin(), a.end(),
                [&](int u, int v) { return at[u].size() < at[v].size(); });
            int first = -1;
            bool multiple = false;
            for (int j : at[anchor]) {
                bool fits = std::all_of(a.begin(), a.end(), [&](int u) {
                    return u == anchor || std::binary_search(at[u].begin(), at[u].end(), j);
                });
                if (!fits) continue;
                if (first != -1) {
                    multiple = true;
                    break;
                }
                first = j;
            }
            if (first == -1) return std::nullopt;
            if (!multiple || chosen == -1) {
                chosen = i;
                side = first;
            }
            if (!multiple) break;
        }
        const auto& f = fragments[chosen];
        int s = f.attachments[0], t = f.attachments[1];
        std::vector<int> ear{s, t};
        if (f.chord != -1) {
            in_edge[f.chord] = true;
            --remaining;
        } else {
            std::fill(parent.begin(), parent.end(), -1);
            std::vector<int> q{s};
            parent[s] = s;
            for (std::size_t i = 0; i < q.size() && parent[t] == -1; ++i) {
                for (auto [v, id] : g.adj[q[i]]) {
                    if (in_edge[id] || parent[v] != -1) continue;
                    if (in_vertex[v] && (v != t || q[i] == s)) continue;
                    if (v != t && component[v] != f.root) continue;
                    parent[v] = q[i];
                    parent_edge[v] = id;
                    q.push_back(v);
                }
            }
            if (parent[t] == -1) throw std::logic_error("missing DMP ear");
            ear.clear();
            for (int v = t; v != s; v = parent[v]) {
                ear.push_back(v);
                in_vertex[v] = true;
                in_edge[parent_edge[v]] = true;
                --remaining;
            }
            ear.push_back(s);
            std::reverse(ear.begin(), ear.end());
        }

        Face old = std::move(faces[side]);
        auto boundary = [&](int from, int to) {
            Face walk;
            auto i = static_cast<std::size_t>(std::find(old.begin(), old.end(), from) - old.begin());
            while (old[i] != to) {
                walk.push_back(old[i]);
                i = (i + 1) % old.size();
            }
            walk.push_back(to);
            return walk;
        };
        faces[side] = boundary(s, t);
        faces[side].insert(faces[side].end(), ear.rbegin() + 1, ear.rend() - 1);
        Face second = boundary(t, s);
        second.insert(second.end(), ear.begin() + 1, ear.end() - 1);
        faces.push_back(std::move(second));
    }
    return faces;
}

inline std::optional<std::vector<std::vector<Face>>> dmp(const Graph& original) {
    original.undirected();
    Graph g(original.n);
    std::set<std::pair<int, int>> seen;
    for (auto [u, v, w] : original.edges) {
        if (u > v) std::swap(u, v);
        if (u != v && seen.emplace(u, v).second) g.insert(u, v);
    }
    std::vector<std::vector<Face>> result;
    std::vector<int> local(g.n);
    auto decomposition = lowlink(g);
    for (const auto& block : decomposition.blocks) {
        if (block.vertices.size() < 3) continue;
        Graph sub(static_cast<int>(block.vertices.size()));
        for (int i = 0; i < sub.n; ++i) local[block.vertices[i]] = i;
        for (int id : block.edges) {
            auto [u, v, w] = g.edges[id];
            sub.insert(local[u], local[v]);
        }
        auto faces = dmp_block(sub);
        if (!faces) return std::nullopt;
        for (auto& face : *faces)
            for (int& u : face) u = block.vertices[u];
        result.push_back(std::move(*faces));
    }
    return result;
}
} // namespace gta
// src/sets_color.hpp


namespace gta {
inline std::vector<int> maximal_matching(const Graph& g) {
    g.undirected();
    std::vector<int> matching;
    std::vector<bool> used(g.n);
    for (int id = 0; id < g.size(); ++id) {
        auto [u, v, w] = g.edges[id];
        if (u == v || used[u] || used[v]) continue;
        matching.push_back(id);
        used[u] = used[v] = true;
    }
    return matching;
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

inline std::vector<int> greedy_independent_set(const Graph& g) {
    g.undirected();
    g.simple();
    std::vector<int> degree(g.n), result;
    std::vector<bool> alive(g.n, true);
    using Item = std::pair<int, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
    for (int u = 0; u < g.n; ++u) {
        degree[u] = static_cast<int>(g.adj[u].size());
        q.emplace(degree[u], u);
    }
    auto erase = [&](int u) {
        alive[u] = false;
        for (auto a : g.adj[u]) {
            if (!alive[a.to]) continue;
            q.emplace(--degree[a.to], a.to);
        }
    };
    while (!q.empty()) {
        auto [d, u] = q.top();
        q.pop();
        if (!alive[u] || degree[u] != d) continue;
        result.push_back(u);
        erase(u);
        for (auto a : g.adj[u]) if (alive[a.to]) erase(a.to);
    }
    return result;
}

inline std::vector<int> approximate_vertex_cover(const Graph& g) {
    g.undirected();
    g.simple();
    std::vector<int> vertices;
    for (int id : maximal_matching(g)) {
        vertices.push_back(g.edges[id].u);
        vertices.push_back(g.edges[id].v);
    }
    return vertices;
}

inline std::vector<int> greedy_dominating_set(const Graph& g) {
    g.undirected();
    g.simple();
    std::vector<int> gain(g.n), result;
    std::vector<bool> covered(g.n);
    using Item = std::pair<int, int>;
    std::priority_queue<Item> q;
    for (int u = 0; u < g.n; ++u) {
        gain[u] = static_cast<int>(g.adj[u].size()) + 1;
        q.emplace(gain[u], u);
    }
    auto cover = [&](int u) {
        if (covered[u]) return;
        covered[u] = true;
        for (auto a : g.adj[u])
            if (!covered[a.to]) q.emplace(--gain[a.to], a.to);
    };
    while (!q.empty()) {
        auto [score, u] = q.top();
        q.pop();
        if (covered[u] || score != gain[u]) continue;
        result.push_back(u);
        cover(u);
        for (auto a : g.adj[u]) cover(a.to);
    }
    return result;
}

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
inline std::vector<int> misra_gries(const Graph& g) {
    g.undirected();
    g.simple();
    std::vector<int> colors(g.size());
    std::vector<std::map<int, int>> incident(g.n);
    auto other_end = [&](int id, int u) { return g.edges[id].u ^ g.edges[id].v ^ u; };
    auto paint = [&](int id, int color) {
        colors[id] = color;
        if (color) {
            incident[g.edges[id].u][color] = id;
            incident[g.edges[id].v][color] = id;
        }
    };
    auto erase = [&](int id) {
        int color = colors[id];
        if (!color) return;
        incident[g.edges[id].u].erase(color);
        incident[g.edges[id].v].erase(color);
        colors[id] = 0;
    };
    auto missing = [&](int u) {
        int color = 1;
        for (auto [present, id] : incident[u]) {
            if (present != color) break;
            ++color;
        }
        return color;
    };
    std::vector<int> marked(g.n, -1);
    for (int id = 0; id < g.size(); ++id) {
        int center = g.edges[id].u;
        std::vector<Arc> fan{{g.edges[id].v, id}};
        marked[fan.front().to] = id;
        while (true) {
            int end = fan.back().to;
            auto best = g.adj[center].end();
            for (auto it = g.adj[center].begin(); it != g.adj[center].end(); ++it) {
                int c = colors[it->id];
                if (c && marked[it->to] != id && !incident[end].count(c)) {
                    best = it;
                    break;
                }
            }
            if (best == g.adj[center].end()) break;
            fan.push_back(*best);
            marked[best->to] = id;
        }
        int c = missing(center), d = missing(fan.back().to);
        std::vector<std::pair<int, int>> chain;
        int u = center;
        for (int next = d;; next = next == c ? d : c) {
            auto it = incident[u].find(next);
            if (it == incident[u].end()) break;
            int e = it->second;
            chain.emplace_back(e, next == c ? d : c);
            u = other_end(e, u);
        }
        for (auto [e, color] : chain) erase(e);
        for (auto [e, color] : chain) paint(e, color);

        int stop = 0;
        while (stop < static_cast<int>(fan.size()) && incident[fan[stop].to].count(d)) ++stop;
        if (stop == static_cast<int>(fan.size())) throw std::logic_error("fan has no rotation endpoint");
        for (int i = 0; i < stop; ++i) {
            int color = colors[fan[i+1].id];
            erase(fan[i+1].id);
            paint(fan[i].id, color);
        }
        paint(fan[stop].id, d);
    }
    return colors;
}

inline std::vector<int> greedy_vertex_coloring(const Graph& g) {
    g.undirected();
    g.simple();
    std::vector<int> order(g.n), mark(g.n + 1, -1), colors(g.n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int u, int v) {
        return g.adj[u].size() > g.adj[v].size();
    });
    for (int u : order) {
        for (auto a : g.adj[u]) mark[colors[a.to]] = u;
        int c = 1;
        while (mark[c] == u) ++c;
        colors[u] = c;
    }
    return colors;
}
} // namespace gta
// src/weighted.hpp


namespace gta {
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
inline Paths bellman_ford(const Graph& g, int source) {
    if (source != -1) g.vertex(source);
    Paths r{std::vector<Weight>(g.n, source == -1 ? 0 : inf), std::vector<int>(g.n, -1),
            std::vector<int>(g.n, -1), std::vector<bool>(g.n)};
    if (source != -1) r.distance[source] = 0;
    std::vector<int> changed;
    std::vector<Weight> previous(g.n);
    for (int pass = 0; pass < g.n; ++pass) {
        bool any = false;
        previous = r.distance;
        for (int u = 0; u < g.n; ++u) {
            if (previous[u] == inf) continue;
            for (auto [v, id] : g.adj[u]) {
                Weight candidate = add(previous[u], g.edges[id].w);
                if (candidate >= r.distance[v]) continue;
                r.distance[v] = candidate;
                r.parent[v] = u;
                r.parent_edge[v] = id;
                any = true;
                if (pass == g.n - 1 && !r.unbounded[v]) {
                    r.unbounded[v] = true;
                    changed.push_back(v);
                }
            }
        }
        if (!any) break;
    }
    for (std::size_t i = 0; i < changed.size(); ++i) {
        for (auto a : g.adj[changed[i]]) {
            if (r.unbounded[a.to]) continue;
            r.unbounded[a.to] = true;
            changed.push_back(a.to);
        }
    }
    return r;
}

inline std::vector<std::vector<Weight>> floyd_warshall(const Graph& g) {
    auto d = matrix(g, true);
    // Once a negative pivot is reached, paths through its cycle are unbounded.
    // Saturate negative intermediate sums and classify them after reachability closes.
    for (int k = 0; k < g.n; ++k)
        for (int i = 0; i < g.n; ++i) {
            if (d[i][k] == inf) continue;
            for (int j = 0; j < g.n; ++j) {
                if (d[k][j] == inf) continue;
                Weight candidate = d[i][k] + d[k][j];
                d[i][j] = std::min(d[i][j], std::max(-inf, candidate));
            }
        }
    for (int k = 0; k < g.n; ++k) {
        if (d[k][k] >= 0) continue;
        for (int i = 0; i < g.n; ++i) {
            if (d[i][k] == inf) continue;
            for (int j = 0; j < g.n; ++j)
                if (d[k][j] != inf) d[i][j] = -inf;
        }
    }
    return d;
}

inline std::vector<std::vector<Weight>> johnson(const Graph& g) {
    auto potential = bellman_ford(g, -1);
    require(std::none_of(potential.unbounded.begin(), potential.unbounded.end(),
                         [](bool x) { return x; }), "Johnson requires no negative cycles");
    Graph reweighted(g.n, true);
    for (int u = 0; u < g.n; ++u)
        for (auto [v, id] : g.adj[u])
            reweighted.insert(u, v, add(g.edges[id].w,
                                        add(potential.distance[u], -potential.distance[v])));
    std::vector<std::vector<Weight>> result;
    for (int s = 0; s < g.n; ++s) {
        auto row = dijkstra(reweighted, s, false).distance;
        for (int t = 0; t < g.n; ++t)
            row[t] = add(row[t], add(potential.distance[t], -potential.distance[s]));
        result.push_back(std::move(row));
    }
    return result;
}

struct SpanningForest {
    Weight cost = 0;
    int trees;
    std::vector<int> edges;
};

inline SpanningForest prim(const Graph& g) {
    g.undirected();
    SpanningForest r{0, 0, {}};
    std::vector<bool> used(g.n);
    using Item = std::tuple<Weight, int, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
    auto take = [&](int u) {
        used[u] = true;
        for (auto [v, id] : g.adj[u])
            if (!used[v]) q.emplace(g.edges[id].w, v, id);
    };
    for (int root = 0; root < g.n; ++root) {
        if (used[root]) continue;
        ++r.trees;
        take(root);
        while (!q.empty()) {
            auto [w, v, id] = q.top();
            q.pop();
            if (used[v]) continue;
            r.cost = add(r.cost, w);
            r.edges.push_back(id);
            take(v);
        }
    }
    return r;
}

inline SpanningForest kruskal(const Graph& g) {
    g.undirected();
    SpanningForest r{0, g.n, {}};
    DisjointSets sets(g.n);
    std::vector<int> order(g.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        return std::tie(g.edges[a].w, a) < std::tie(g.edges[b].w, b);
    });
    for (int id : order) {
        auto [u, v, w] = g.edges[id];
        if (!sets.join(u, v)) continue;
        r.cost = add(r.cost, w);
        --r.trees;
        r.edges.push_back(id);
    }
    return r;
}

constexpr int subset_limit = 22;

// Positive transformed weights force a maximum-weight matching on an
// even complete graph to be perfect. All perfect pairings have n/2 edges.
inline std::vector<std::pair<int, int>> minimum_pairing(
    const std::vector<int>& vertices, const std::vector<std::vector<Weight>>& distance) {
    int n = static_cast<int>(vertices.size());
    require(n % 2 == 0, "minimum pairing requires an even count");
    Graph complete(n);
    Weight maximum = 0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            Weight w = distance[vertices[i]][vertices[j]];
            require(w >= 0 && w < inf, "minimum pairing requires finite nonnegative weights");
            maximum = std::max(maximum, w);
        }
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            complete.insert(i, j, maximum - distance[vertices[i]][vertices[j]] + 1);
    auto match = weighted_blossom(complete);
    if (2 * match.edges.size() != vertices.size())
        throw std::logic_error("transformed complete graph has no perfect matching");
    std::vector<std::pair<int, int>> result;
    for (int id : match.edges) {
        auto [u, v, w] = complete.edges[id];
        result.emplace_back(vertices[u], vertices[v]);
    }
    return result;
}

inline std::optional<std::vector<int>> hamiltonian(const Graph& g, bool cycle) {
    require(g.n <= subset_limit, "Hamilton subset DP requires at most 22 vertices");
    if (g.n == 0) return std::nullopt;
    if (cycle && g.n == 1) {
        if (!g.adj[0].empty()) return std::vector<int>{0, 0};
        return std::nullopt;
    }
    if (cycle && g.n == 2 && !g.directed) {
        int cross = 0;
        for (auto a : g.adj[0]) if (a.to == 1) ++cross;
        if (cross >= 2) return std::vector<int>{0, 1, 0};
        return std::nullopt;
    }
    std::vector<std::uint32_t> predecessors(g.n);
    for (int u = 0; u < g.n; ++u)
        for (auto a : g.adj[u]) predecessors[a.to] |= 1u << u;
    std::uint32_t full = (1u << g.n) - 1;
    std::vector<std::uint32_t> ends(full + 1);
    for (int u = 0; u < (cycle ? 1 : g.n); ++u) ends[1u << u] = 1u << u;
    for (std::uint32_t mask = 1; mask <= full; ++mask) {
        if (cycle && !(mask & 1)) continue;
        for (int v = 0; v < g.n; ++v) {
            auto bit = 1u << v;
            if ((mask & bit) && (ends[mask ^ bit] & predecessors[v])) ends[mask] |= bit;
        }
    }
    std::uint32_t candidates = ends[full];
    if (cycle) candidates &= predecessors[0];
    if (!candidates) return std::nullopt;
    std::vector<int> path;
    for (auto mask = full; mask;) {
        int v = 0;
        while (!(candidates & (1u << v))) ++v;
        path.push_back(v);
        mask ^= 1u << v;
        candidates = ends[mask] & predecessors[v];
    }
    std::reverse(path.begin(), path.end());
    if (cycle) path.push_back(path.front());
    return path;
}

struct Route {
    Weight cost = 0;
    Trail trail;
};

inline Route postman(const Graph& g) {
    g.undirected();
    require(g.n > 0 && components(g).size() == 1, "postman requires a nonempty connected graph");
    for (auto e : g.edges) require(e.w >= 0, "postman requires nonnegative weights");
    std::vector<int> odd;
    for (int u = 0; u < g.n; ++u)
        if (g.adj[u].size() % 2) odd.push_back(u);
    Graph augmented = g;
    std::vector<int> original(g.size());
    std::iota(original.begin(), original.end(), 0);
    std::vector<Paths> paths;
    std::vector<std::vector<Weight>> distance(odd.size());
    std::vector<int> indices(odd.size());
    std::iota(indices.begin(), indices.end(), 0);
    for (int i : indices) {
        paths.push_back(dijkstra(g, odd[i], false));
        for (int v : odd) distance[i].push_back(paths[i].distance[v]);
    }
    for (auto [i, j] : minimum_pairing(indices, distance)) {
        for (int v = odd[j]; v != odd[i]; v = paths[i].parent[v]) {
            int id = paths[i].parent_edge[v];
            auto [a, b, w] = g.edges[id];
            augmented.insert(a, b, w);
            original.push_back(id);
        }
    }
    Route result{0, hierholzer(augmented).value()};
    for (int& id : result.trail.edges) {
        id = original[id];
        result.cost = add(result.cost, g.edges[id].w);
    }
    return result;
}

inline Route tsp(const Graph& g, int start, bool christofides) {
    g.undirected();
    g.simple();
    g.vertex(start);
    for (auto e : g.edges) require(e.w >= 0, "TSP requires nonnegative weights");
    require(static_cast<Weight>(g.size()) == static_cast<Weight>(g.n) * (g.n - 1) / 2,
            "TSP requires a complete graph");
    auto distance = matrix(g, true);
    Route result;
    auto& tour = result.trail.vertices;
    tour.push_back(start);
    std::vector<bool> seen(g.n);
    seen[start] = true;
    if (christofides) {
        Graph augmented(g.n);
        for (int id : kruskal(g).edges) {
            auto [u, v, w] = g.edges[id];
            augmented.insert(u, v, w);
        }
        std::vector<int> odd;
        for (int u = 0; u < g.n; ++u)
            if (augmented.adj[u].size() % 2) odd.push_back(u);
        for (auto [u, v] : minimum_pairing(odd, distance)) augmented.insert(u, v);
        auto walk = hierholzer(augmented, start).value();
        for (int u : walk.vertices) {
            if (seen[u]) continue;
            seen[u] = true;
            tour.push_back(u);
        }
    } else {
        while (static_cast<int>(tour.size()) < g.n) {
            int closest = -1, u = tour.back();
            for (int v = 0; v < g.n; ++v)
                if (!seen[v] && (closest == -1 || distance[u][v] < distance[u][closest]))
                    closest = v;
            seen[closest] = true;
            tour.push_back(closest);
        }
    }
    tour.push_back(start);
    for (std::size_t i = 1; i < tour.size(); ++i)
        result.cost = add(result.cost, distance[tour[i-1]][tour[i]]);
    return result;
}
} // namespace gta

#if GTA_OJ == 1003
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
#else
using namespace gta;
using std::cin;
using std::cout;

Graph graph_case(bool directed = false, bool weighted = false, int base = 1) {
    int n, m;
    cin >> n >> m;
    return read_graph(cin, n, m, directed, weighted, base);
}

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

#if GTA_OJ == 1005 || GTA_OJ == 8435 || GTA_OJ == 2006
    const int base = GTA_OJ == 2006 ? 0 : 1;
    auto g = graph_case(false, false, base);
    std::vector<std::vector<int>> blocks;
    auto r = lowlink(g);
    for (auto& b : r.blocks) blocks.push_back(std::move(b.vertices));
    groups(blocks, base);
#elif GTA_OJ == 1006 || GTA_OJ == 3386
    int tests = 1;
    if constexpr (GTA_OJ == 1006) cin >> tests;
    while (tests--) {
        std::vector<int> part;
        auto g = bipartite_case(1, part);
        cout << hopcroft_karp(g, part).edges.size() << '\n';
    }
#elif GTA_OJ == 1007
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
#elif GTA_OJ == 1008 || GTA_OJ == 5905
    auto g = graph_case(true, true);
    std::vector<std::vector<Weight>> rows;
    try { rows = johnson(g); }
    catch (const std::invalid_argument&) { cout << "-1\n"; return 0; }
    for (int i = 0; i < g.n; ++i) {
        Weight aggregate = 0;
        for (int j = 0; j < g.n; ++j) {
            Weight d = rows[i][j];
            if constexpr (GTA_OJ == 5905) aggregate += (j + 1LL) * (d == inf ? 1000000000 : d);
            else aggregate ^= (j + 1LL) + (d == inf ? 0 : (d < 0 ? -d : d));
        }
        if constexpr (GTA_OJ == 5905) cout << aggregate << '\n';
        else cout << (i ? " " : "") << aggregate;
    }
    if constexpr (GTA_OJ == 1008) cout << '\n';
#elif GTA_OJ == 1010
    int tests;
    cin >> tests;
    while (tests--) {
        auto scc = tarjan(graph_case(true));
        cout << std::count_if(scc.groups.begin(), scc.groups.end(),
                              [](const auto& group) { return group.size() > 1; }) << '\n';
    }
#elif GTA_OJ == 1013
    int tests;
    cin >> tests;
    while (tests--) {
        auto g = graph_case();
        auto cover = minimum_edge_cover(g);
        if (!cover) { cout << "-1\n"; continue; }
        cout << cover->size() << '\n';
        for (int id : *cover) cout << g.edges[id].u + 1 << ' ' << g.edges[id].v + 1 << '\n';
    }
#elif GTA_OJ == 1015
    int tests;
    cin >> tests;
    while (tests--) cout << (dmp(graph_case()) ? "YES\n" : "NO\n");
#elif GTA_OJ == 3366 || GTA_OJ == 2008
    const int base = GTA_OJ == 2008 ? 0 : 1;
    auto r = kruskal(graph_case(false, true, base));
    if (r.trees != 1) cout << "orz\n";
    else cout << r.cost << '\n';
    if constexpr (GTA_OJ == 2008) line(r.edges);
#elif GTA_OJ == 3376
    int n, m, s, t;
    cin >> n >> m >> s >> t;
    auto g = read_graph(cin, n, m, true, true, 1);
    cout << max_flow(g, s - 1, t - 1, FlowMethod::dinic).value << '\n';
#elif GTA_OJ == 3388
    auto points = indices(lowlink(graph_case(), false).cut);
    for (int& u : points) ++u;
    cout << points.size() << '\n';
    line(points);
#elif GTA_OJ == 4779
    int n, m, source;
    cin >> n >> m >> source;
    auto g = read_graph(cin, n, m, true, true, 1);
    auto d = dijkstra(g, source - 1).distance;
    for (auto& value : d) if (value == inf) value = 2147483647;
    line(d);
#elif GTA_OJ == 8436 || GTA_OJ == 2007
    const int base = GTA_OJ == 2007 ? 0 : 1;
    auto g = graph_case(false, false, base);
    groups(components(g, lowlink(g, false).bridge), base);
#elif GTA_OJ == 2001
    auto g = graph_case(false, false, 0);
    auto m = blossom(g);
    cout << m.edges.size() << '\n';
    for (int id : m.edges) cout << g.edges[id].u << ' ' << g.edges[id].v << '\n';
#elif GTA_OJ == 2009
    auto g = graph_case(false, true, 0);
    auto m = weighted_blossom(g);
    cout << m.edges.size() << ' ' << m.weight << '\n';
    for (int id : m.edges) cout << g.edges[id].u << ' ' << g.edges[id].v << '\n';
#elif GTA_OJ == 10296
    int n, m;
    while (cin >> n && n != 0) {
        cin >> m;
        auto g = read_graph(cin, n, m, false, true, 1);
        cout << postman(g).cost << '\n';
    }
#elif GTA_OJ == 2002 || GTA_OJ == 2003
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
#elif GTA_OJ == 2004
    groups(tarjan(graph_case(true, false, 0)).groups);
#elif GTA_OJ == 2005
    std::vector<int> part;
    auto g = bipartite_case(0, part);
    auto colors = bipartite_edge_coloring(g, part);
    cout << maximum_degree(g) << '\n';
    for (int c : colors) cout << c - 1 << '\n';
#else
#error Unknown submission target
#endif
}
#endif
