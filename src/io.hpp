
#pragma once
#include "graph.hpp"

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
