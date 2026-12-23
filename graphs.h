#pragma once
// graphs.h — генераторы тестовых графов для эксперимента.
//
// Все графы неориентированные, с целыми весами; список рёбер перемешивается,
// после чего рёбрам присваиваются номера id = позиция в списке (случайный порядок
// рёбер исключает влияние порядка генерации на скорость алгоритмов).

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <random>
#include <unordered_set>
#include <vector>

#include "mst.h"

namespace gen {

using Rng = std::mt19937_64;

inline std::uint32_t random_weight(Rng& rng, std::uint32_t wmax) {
    return 1u + static_cast<std::uint32_t>(rng() % wmax);
}

inline void finish(mst::Graph& g, Rng& rng) {
    std::shuffle(g.edges.begin(), g.edges.end(), rng);
    for (std::size_t i = 0; i < g.edges.size(); ++i) g.edges[i].id = static_cast<int>(i);
}

// Случайный связный граф без петель и кратных рёбер с ровно m рёбрами:
// случайное остовное дерево + случайные дополнительные рёбра.
// Веса — случайные целые из [1, wmax]. Если m равно числу пар вершин,
// получается полный граф. Генерация быстра при m не больше 3/4 числа пар.
inline mst::Graph random_connected(int n, long long m, std::uint32_t wmax, Rng& rng) {
    mst::Graph g;
    g.n = n;
    if (n <= 0) return g;
    const long long pairs = 1LL * n * (n - 1) / 2;
    if (m > pairs) m = pairs;
    if (m < n - 1) m = n - 1;
    g.edges.reserve(static_cast<std::size_t>(m));
    if (m == pairs) {
        for (int u = 0; u < n; ++u) {
            for (int v = u + 1; v < n; ++v) {
                g.edges.push_back({u, v, random_weight(rng, wmax), 0});
            }
        }
    } else {
        std::vector<int> perm(static_cast<std::size_t>(n));
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        std::unordered_set<std::uint64_t> used;
        used.reserve(static_cast<std::size_t>(m) * 2);
        auto key = [n](int a, int b) {
            if (a > b) std::swap(a, b);
            return static_cast<std::uint64_t>(a) * static_cast<std::uint64_t>(n) +
                   static_cast<std::uint64_t>(b);
        };
        for (int i = 1; i < n; ++i) {  // случайное остовное дерево
            const int u = perm[static_cast<std::size_t>(i)];
            const int v = perm[static_cast<std::size_t>(rng() % static_cast<std::uint64_t>(i))];
            used.insert(key(u, v));
            g.edges.push_back({u, v, random_weight(rng, wmax), 0});
        }
        while (static_cast<long long>(g.edges.size()) < m) {  // дополнительные рёбра
            const int u = static_cast<int>(rng() % static_cast<std::uint64_t>(n));
            const int v = static_cast<int>(rng() % static_cast<std::uint64_t>(n));
            if (u != v && used.insert(key(u, v)).second) {
                g.edges.push_back({u, v, random_weight(rng, wmax), 0});
            }
        }
    }
    finish(g, rng);
    return g;
}

// Решётка side × side (n = side², m = 2·side·(side − 1)), веса случайные.
inline mst::Graph grid(int side, std::uint32_t wmax, Rng& rng) {
    mst::Graph g;
    g.n = side * side;
    for (int r = 0; r < side; ++r) {
        for (int c = 0; c < side; ++c) {
            const int id = r * side + c;
            if (c + 1 < side) g.edges.push_back({id, id + 1, random_weight(rng, wmax), 0});
            if (r + 1 < side) g.edges.push_back({id, id + side, random_weight(rng, wmax), 0});
        }
    }
    finish(g, rng);
    return g;
}

// Путь из n вершин с весами «функции линейки»: вес i-го ребра равен 1 + число
// конечных нулей в двоичной записи числа i + 1. Для n = 2^k на каждой фазе
// Борувки число компонент уменьшается ровно вдвое, то есть фаз ровно k —
// худший случай по числу фаз. Номера вершин и порядок рёбер перемешаны.
inline mst::Graph path_ruler(int n, Rng& rng) {
    mst::Graph g;
    g.n = n;
    std::vector<int> label(static_cast<std::size_t>(n));
    std::iota(label.begin(), label.end(), 0);
    std::shuffle(label.begin(), label.end(), rng);
    for (int i = 0; i + 1 < n; ++i) {
        const std::uint32_t w = 1u + static_cast<std::uint32_t>(std::countr_zero(static_cast<unsigned>(i + 1)));
        g.edges.push_back({label[static_cast<std::size_t>(i)], label[static_cast<std::size_t>(i) + 1], w, 0});
    }
    finish(g, rng);
    return g;
}

}  // namespace gen
