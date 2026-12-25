
#pragma once
#include "graph.hpp"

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
