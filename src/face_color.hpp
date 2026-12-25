
#pragma once
#include "planar.hpp"

namespace gta {
// Glue block embeddings along cut vertices. The shared face remains the
// exterior of the attached block, and receives both sides of an attached bridge.
inline std::optional<Graph> planar_dual(const Graph& g) {
    g.undirected();
    g.simple();
    auto embedding = dmp(g);
    if (!embedding) return std::nullopt;
    auto r = lowlink(g);
    std::vector<std::vector<int>> incident(g.n);
    std::vector<int> embedding_id(r.blocks.size(), -1);
    int index = 0;
    for (int b = 0; b < static_cast<int>(r.blocks.size()); ++b) {
        for (int u : r.blocks[b].vertices) incident[u].push_back(b);
        if (r.blocks[b].vertices.size() >= 3) embedding_id[b] = index++;
    }
    std::map<std::pair<int, int>, int> edge_id;
    auto endpoints = [](int u, int v) { return std::make_pair(std::min(u, v), std::max(u, v)); };
    for (int id = 0; id < g.size(); ++id)
        edge_id[endpoints(g.edges[id].u, g.edges[id].v)] = id;

    std::vector<std::pair<int, int>> sides(g.size(), {-1, -1});
    std::vector<int> face_at_vertex(g.n, -1);
    std::vector<bool> used(r.blocks.size());
    int face_count = 1;
    for (int root = 0; root < g.n; ++root) {
        if (face_at_vertex[root] != -1) continue;
        face_at_vertex[root] = 0;
        std::vector<int> q{root};
        for (std::size_t i = 0; i < q.size(); ++i) {
            int u = q[i];
            auto touch = [&](int v, int face) {
                if (face_at_vertex[v] != -1) return;
                face_at_vertex[v] = face;
                q.push_back(v);
            };
            for (int b : incident[u]) {
                if (used[b]) continue;
                used[b] = true;
                const auto& block = r.blocks[b];
                if (embedding_id[b] == -1) {
                    for (int v : block.vertices) touch(v, face_at_vertex[u]);
                    for (int id : block.edges) sides[id] = {face_at_vertex[u], face_at_vertex[u]};
                    continue;
                }
                const auto& faces = (*embedding)[embedding_id[b]];
                bool joined = false;
                for (const auto& face : faces) {
                    bool exterior = !joined && std::find(face.begin(), face.end(), u) != face.end();
                    int id = exterior ? face_at_vertex[u] : face_count++;
                    joined |= exterior;
                    for (std::size_t j = 0; j < face.size(); ++j) {
                        int v = face[j], w = face[(j + 1) % face.size()];
                        touch(v, id);
                        auto& pair = sides[edge_id.at(endpoints(v, w))];
                        (pair.first == -1 ? pair.first : pair.second) = id;
                    }
                }
            }
        }
    }
    Graph dual(face_count);
    for (auto [a, b] : sides) dual.insert(a, b);
    return dual;
}

// A vertex of degree five has two nonadjacent neighbors. Merge that pair
// via the deleted vertex and expand the planar minor in reverse order.
inline std::vector<int> five_color_planar(const Graph& g) {
    std::vector<std::set<int>> adj(g.n);
    std::set<std::pair<int, int>> by_degree;
    for (int u = 0; u < g.n; ++u) {
        for (auto a : g.adj[u]) adj[u].insert(a.to);
        by_degree.emplace(static_cast<int>(adj[u].size()), u);
    }
    auto remove = [&](int u) {
        by_degree.erase({static_cast<int>(adj[u].size()), u});
        for (int v : adj[u]) {
            by_degree.erase({static_cast<int>(adj[v].size()), v});
            adj[v].erase(u);
            by_degree.emplace(static_cast<int>(adj[v].size()), v);
        }
        adj[u].clear();
    };
    struct Step {
        int u, kept = -1, merged = -1;
        std::vector<int> neighbors;
    };
    std::vector<Step> steps;
    while (!by_degree.empty()) {
        auto [degree, u] = *by_degree.begin();
        if (degree > 5) throw std::logic_error("expected a simple planar minor");
        Step step{u, -1, -1, {adj[u].begin(), adj[u].end()}};
        remove(u);
        if (degree == 5) {
            for (int a : step.neighbors)
                for (int b : step.neighbors)
                    if (a < b && !adj[a].count(b) && step.kept == -1) {
                        step.kept = a;
                        step.merged = b;
                    }
            if (step.kept == -1) throw std::logic_error("five neighbors induce a clique");
            int a = step.kept, b = step.merged;
            auto neighbors = adj[b];
            remove(b);
            for (int v : neighbors) {
                if (adj[a].count(v)) continue;
                by_degree.erase({static_cast<int>(adj[a].size()), a});
                by_degree.erase({static_cast<int>(adj[v].size()), v});
                adj[a].insert(v);
                adj[v].insert(a);
                by_degree.emplace(static_cast<int>(adj[a].size()), a);
                by_degree.emplace(static_cast<int>(adj[v].size()), v);
            }
        }
        steps.push_back(std::move(step));
    }
    std::vector<int> colors(g.n);
    for (auto it = steps.rbegin(); it != steps.rend(); ++it) {
        if (it->merged != -1) colors[it->merged] = colors[it->kept];
        bool used[6]{};
        for (int v : it->neighbors) used[colors[v]] = true;
        int color = 1;
        while (color <= 5 && used[color]) ++color;
        if (color > 5) throw std::logic_error("five-color extension failed");
        colors[it->u] = color;
    }
    return colors;
}

inline std::vector<int> color_faces(const Graph& dual) {
    Graph simple(dual.n);
    std::set<std::pair<int, int>> seen;
    for (auto [u, v, w] : dual.edges) {
        if (u > v) std::swap(u, v);
        if (u != v && seen.emplace(u, v).second) simple.insert(u, v);
    }
    return five_color_planar(simple);
}
} // namespace gta
