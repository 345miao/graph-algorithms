
#pragma once
#include "weighted_matching.hpp"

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
