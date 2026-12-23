#pragma once
// mst.h — алгоритмы Краскала и Борувки для построения минимального остовного дерева
// (для несвязного графа — минимального остовного леса). Курсовая работа
// «Сравнительный анализ алгоритмов нахождения минимального остовного дерева:
// алгоритм Краскала и алгоритм Борувки».
//
// Граф — список рёбер. Каждое ребро имеет номер id (его позиция во входном списке).
// Рёбра сравниваются по паре (вес, номер): порядок строгий, поэтому минимальное
// остовное дерево единственно, и оба алгоритма обязаны выбрать один и тот же набор
// рёбер даже при равных весах. Для Борувки такой порядок обязателен: без него при
// равных весах компоненты могут выбрать рёбра, образующие цикл.
//
// Все алгоритмы получают рабочую копию списка рёбер (её можно переставлять и
// сокращать) и заранее выделенный рабочий буфер Workspace, поэтому выделение
// памяти в замер времени не входит. Инициализация системы непересекающихся
// множеств (СНМ) — часть алгоритма и входит в замер.
//
// Шаблонные параметры: COUNT — считать операции (в замерах времени выключено,
// счётчики вырезаются на этапе компиляции), RECORD — запоминать номера выбранных
// рёбер (нужно только тестам).

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

namespace mst {

struct Edge {
    int u, v;
    std::uint32_t w;
    int id;  // номер ребра во входном списке: разрешает равенство весов
};

struct Graph {
    int n = 0;
    std::vector<Edge> edges;
};

struct Stats {
    std::uint64_t cmp = 0;     // сравнения рёбер по паре (вес, номер)
    std::uint64_t finds = 0;   // вызовы find
    std::uint64_t hops = 0;    // шаги цикла внутри find (переходы к родителю)
    std::uint64_t scans = 0;   // просмотры рёбер
    std::uint64_t phases = 0;  // число фаз (только для Борувки)
};

struct Result {
    std::uint64_t weight = 0;  // суммарный вес остова
    int count = 0;             // число рёбер в остове
    int components = 0;        // число компонент связности (1 для связного графа)
    Stats st;
};

// Рабочая память алгоритмов; создаётся один раз до замеров.
struct Workspace {
    std::vector<int> parent, sz, best;
    std::vector<int> picked;  // номера выбранных рёбер (только при RECORD)
    explicit Workspace(int n) : parent(n), sz(n), best(n) {}
};

inline bool edge_less(const Edge& a, const Edge& b) {
    return a.w < b.w || (a.w == b.w && a.id < b.id);
}

// Контекст: СНМ (объединение по размеру + сжатие путей «пополам») и счётчики.
template <bool COUNT, bool RECORD>
struct Ctx {
    Workspace& ws;
    Stats st;
    int* parent;
    int* sz;

    Ctx(Workspace& w, int n) : ws(w), parent(w.parent.data()), sz(w.sz.data()) {
        std::iota(parent, parent + n, 0);
        std::fill(sz, sz + n, 1);
        if constexpr (RECORD) ws.picked.clear();
    }

    int find(int x) {
        if constexpr (COUNT) ++st.finds;
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];  // сжатие путей «пополам»
            x = parent[x];
            if constexpr (COUNT) ++st.hops;
        }
        return x;
    }

    // ra и rb — корни разных деревьев
    void unite(int ra, int rb) {
        if (sz[ra] < sz[rb]) std::swap(ra, rb);
        parent[rb] = ra;
        sz[ra] += sz[rb];
    }

    bool less(const Edge& a, const Edge& b) {
        if constexpr (COUNT) ++st.cmp;
        return edge_less(a, b);
    }

    void take(const Edge& e, Result& r) {
        r.weight += e.w;
        ++r.count;
        if constexpr (RECORD) ws.picked.push_back(e.id);
    }
};

// ---------------------------------------------------------------------------
// Алгоритм А: Краскал. Рёбра сортируются по возрастанию (вес, номер); затем
// рёбра просматриваются по порядку, и ребро берётся, если соединяет разные
// компоненты (проверка через СНМ). Просмотр прекращается, когда выбрано n − 1
// рёбер.
// ---------------------------------------------------------------------------
template <bool COUNT = false, bool RECORD = false>
Result kruskal(int n, std::vector<Edge>& edges, Workspace& ws) {
    Ctx<COUNT, RECORD> cx(ws, n);
    Result r;
    std::sort(edges.begin(), edges.end(),
              [&cx](const Edge& a, const Edge& b) { return cx.less(a, b); });
    const int need = n - 1;
    for (std::size_t i = 0; i < edges.size() && r.count < need; ++i) {
        const Edge& e = edges[i];
        if constexpr (COUNT) ++cx.st.scans;
        const int ru = cx.find(e.u);
        const int rv = cx.find(e.v);
        if (ru != rv) {
            cx.unite(ru, rv);
            cx.take(e, r);
        }
    }
    r.components = n - r.count;
    r.st = cx.st;
    return r;
}

// ---------------------------------------------------------------------------
// Алгоритм Б: Борувка. Каждая фаза: (1) один проход по всем рёбрам — для каждой
// компоненты находится самое лёгкое выходящее из неё ребро; (2) все найденные
// рёбра добавляются в остов, компоненты объединяются. Число компонент за фазу
// уменьшается не менее чем вдвое, поэтому фаз не больше log2(n).
// ---------------------------------------------------------------------------
template <bool COUNT = false, bool RECORD = false>
Result boruvka(int n, std::vector<Edge>& edges, Workspace& ws) {
    Ctx<COUNT, RECORD> cx(ws, n);
    Result r;
    int* best = ws.best.data();  // best[c] — позиция лучшего ребра компоненты c (корня) или −1
    int comps = n;
    bool progress = true;
    while (progress && comps > 1) {
        progress = false;
        if constexpr (COUNT) ++cx.st.phases;
        std::fill(best, best + n, -1);
        const int m = static_cast<int>(edges.size());
        for (int i = 0; i < m; ++i) {
            const Edge& e = edges[i];
            if constexpr (COUNT) ++cx.st.scans;
            const int ru = cx.find(e.u);
            const int rv = cx.find(e.v);
            if (ru != rv) {
                if (best[ru] < 0 || cx.less(e, edges[best[ru]])) best[ru] = i;
                if (best[rv] < 0 || cx.less(e, edges[best[rv]])) best[rv] = i;
            }
        }
        for (int c = 0; c < n; ++c) {
            if (best[c] >= 0) {
                const Edge& e = edges[best[c]];
                const int ru = cx.find(e.u);
                const int rv = cx.find(e.v);
                if (ru != rv) {  // ребро могли выбрать обе его компоненты — берём один раз
                    cx.unite(ru, rv);
                    cx.take(e, r);
                    --comps;
                    progress = true;
                }
            }
        }
    }
    r.components = comps;
    r.st = cx.st;
    return r;
}

// ---------------------------------------------------------------------------
// Вариант Борувки с отсевом рёбер: ребро, оба конца которого уже в одной
// компоненте, больше не понадобится; при просмотре такие рёбра удаляются из
// списка (список сжимается на месте). В остальном алгоритм тот же.
// ---------------------------------------------------------------------------
template <bool COUNT = false, bool RECORD = false>
Result boruvka_filter(int n, std::vector<Edge>& edges, Workspace& ws) {
    Ctx<COUNT, RECORD> cx(ws, n);
    Result r;
    int* best = ws.best.data();
    int comps = n;
    int m = static_cast<int>(edges.size());
    bool progress = true;
    while (progress && comps > 1) {
        progress = false;
        if constexpr (COUNT) ++cx.st.phases;
        std::fill(best, best + n, -1);
        int kept = 0;
        for (int i = 0; i < m; ++i) {
            const Edge e = edges[i];  // копия: ячейка i может быть перезаписана ниже
            if constexpr (COUNT) ++cx.st.scans;
            const int ru = cx.find(e.u);
            const int rv = cx.find(e.v);
            if (ru != rv) {
                edges[kept] = e;
                if (best[ru] < 0 || cx.less(e, edges[best[ru]])) best[ru] = kept;
                if (best[rv] < 0 || cx.less(e, edges[best[rv]])) best[rv] = kept;
                ++kept;
            }
        }
        m = kept;
        for (int c = 0; c < n; ++c) {
            if (best[c] >= 0) {
                const Edge& e = edges[best[c]];
                const int ru = cx.find(e.u);
                const int rv = cx.find(e.v);
                if (ru != rv) {
                    cx.unite(ru, rv);
                    cx.take(e, r);
                    --comps;
                    progress = true;
                }
            }
        }
    }
    r.components = comps;
    r.st = cx.st;
    return r;
}

// ---------------------------------------------------------------------------
// Эталон для проверки корректности: алгоритм Прима с двоичной кучей по списку
// смежности. Не участвует в замерах времени. Возвращает вес остовного леса,
// число его рёбер и число компонент связности. Петли игнорируются.
// ---------------------------------------------------------------------------
inline Result prim_forest(int n, const std::vector<Edge>& edges) {
    std::vector<int> start(static_cast<std::size_t>(n) + 1, 0);
    for (const Edge& e : edges) {
        if (e.u != e.v) {
            ++start[e.u + 1];
            ++start[e.v + 1];
        }
    }
    for (int i = 0; i < n; ++i) start[i + 1] += start[i];
    std::vector<int> to(static_cast<std::size_t>(start[n]));
    std::vector<std::uint32_t> wt(static_cast<std::size_t>(start[n]));
    std::vector<int> pos(start.begin(), start.end() - 1);
    for (const Edge& e : edges) {
        if (e.u != e.v) {
            to[pos[e.u]] = e.v;
            wt[pos[e.u]++] = e.w;
            to[pos[e.v]] = e.u;
            wt[pos[e.v]++] = e.w;
        }
    }
    using Item = std::pair<std::uint32_t, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
    std::vector<char> seen(static_cast<std::size_t>(n), 0);
    Result r;
    int comps = 0;
    for (int s = 0; s < n; ++s) {
        if (!seen[s]) {
            ++comps;
            seen[s] = 1;
            for (int k = start[s]; k < start[s + 1]; ++k) pq.push(Item(wt[k], to[k]));
            while (!pq.empty()) {
                const Item top = pq.top();
                pq.pop();
                if (!seen[top.second]) {
                    const int v = top.second;
                    seen[v] = 1;
                    r.weight += top.first;
                    ++r.count;
                    for (int k = start[v]; k < start[v + 1]; ++k) pq.push(Item(wt[k], to[k]));
                }
            }
        }
    }
    r.components = comps;
    return r;
}

}  // namespace mst
