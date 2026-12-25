
#pragma once
#include "graph.hpp"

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
