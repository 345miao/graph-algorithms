
#pragma once
#include "matching.hpp"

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
