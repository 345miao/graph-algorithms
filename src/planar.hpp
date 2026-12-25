
#pragma once
#include "graph.hpp"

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
