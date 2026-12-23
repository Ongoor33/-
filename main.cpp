// main.cpp — проверка корректности и эксперимент для курсовой работы
// «Сравнительный анализ алгоритмов нахождения минимального остовного дерева:
// алгоритм Краскала и алгоритм Борувки».
//
// Запуск (имя программы зависит от проекта):
//   mst test                    проверка корректности алгоритмов
//   mst bench > results.csv     эксперимент: таблица результатов в CSV (stdout),
//                               ход выполнения — в stderr
//   mst bench --quick > q.csv   уменьшенное число графов (быстрая проверка)
//
// Методика эксперимента (подробно — в главе 2 пояснительной записки):
//  * для каждого типа графа и размера генерируется набор случайных графов;
//  * каждый граф копируется и по очереди обрабатывается всеми алгоритмами в
//    случайном порядке; перед каждым запуском сортируется посторонний массив
//    (чтобы запуск предыдущего алгоритма не подготавливал предсказатель переходов);
//  * измеряется только вызов функции алгоритма (steady_clock): генерация графа,
//    копирование рёбер, выделение памяти и проверка результата в замер не входят;
//  * число операций (сравнения рёбер, вызовы find, шаги find, просмотры рёбер,
//    фазы) считается отдельным прогоном шаблона с COUNT = true;
//  * результат каждого запуска сверяется с эталоном (алгоритм Прима).

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <random>
#include <vector>

#include "graphs.h"
#include "mst.h"

using clk = std::chrono::steady_clock;

constexpr int kAlgs = 3;
static const char* kAlgName[kAlgs] = {"kruskal", "boruvka", "boruvka_filter"};

template <bool COUNT, bool RECORD>
static mst::Result run_alg(int alg, int n, std::vector<mst::Edge>& e, mst::Workspace& ws) {
    if (alg == 0) return mst::kruskal<COUNT, RECORD>(n, e, ws);
    if (alg == 1) return mst::boruvka<COUNT, RECORD>(n, e, ws);
    return mst::boruvka_filter<COUNT, RECORD>(n, e, ws);
}

static bool same(const mst::Result& a, const mst::Result& b) {
    return a.weight == b.weight && a.count == b.count && a.components == b.components;
}

// ===========================================================================
// Проверка корректности
// ===========================================================================

static long g_checks = 0, g_fail = 0;

// СНМ для независимых проверок (не зависит от реализации в mst.h)
struct SimpleDsu {
    std::vector<int> p;
    explicit SimpleDsu(int n) : p(static_cast<std::size_t>(n)) { std::iota(p.begin(), p.end(), 0); }
    int find(int x) {
        while (p[static_cast<std::size_t>(x)] != x) x = p[static_cast<std::size_t>(x)];
        return x;
    }
    bool unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a == b) return false;
        p[static_cast<std::size_t>(a)] = b;
        return true;
    }
};

// Выбранные рёбра (отсортированные номера) — различные рёбра графа без циклов,
// суммарный вес равен weight. Номер ребра равен его позиции в g.edges.
static bool is_forest(const mst::Graph& g, const std::vector<int>& ids, std::uint64_t weight) {
    SimpleDsu d(g.n);
    std::uint64_t sum = 0;
    for (std::size_t k = 0; k < ids.size(); ++k) {
        const int id = ids[k];
        if (id < 0 || id >= static_cast<int>(g.edges.size())) return false;
        if (k > 0 && ids[k - 1] == id) return false;
        const mst::Edge& e = g.edges[static_cast<std::size_t>(id)];
        if (!d.unite(e.u, e.v)) return false;
        sum += e.w;
    }
    return sum == weight;
}

// Полный перебор: минимальный вес остовного леса (для графов с ≤ 16 рёбрами).
static std::uint64_t brute_force_weight(const mst::Graph& g) {
    const int m = static_cast<int>(g.edges.size());
    SimpleDsu all(g.n);
    int comps = g.n;
    for (const mst::Edge& e : g.edges) {
        if (all.unite(e.u, e.v)) --comps;
    }
    const int need = g.n - comps;  // число рёбер в остовном лесу
    std::uint64_t best = UINT64_MAX;
    for (unsigned mask = 0; mask < (1u << m); ++mask) {
        if (std::popcount(mask) == need) {
            SimpleDsu d(g.n);
            std::uint64_t sum = 0;
            bool ok = true;
            for (int i = 0; i < m && ok; ++i) {
                if (mask & (1u << i)) {
                    const mst::Edge& e = g.edges[static_cast<std::size_t>(i)];
                    ok = d.unite(e.u, e.v);
                    sum += e.w;
                }
            }
            if (ok && sum < best) best = sum;
        }
    }
    return need == 0 ? 0 : best;
}

static void check_graph(const char* name, const mst::Graph& g, bool brute) {
    auto check = [&](bool ok, const char* alg, const char* what) {
        ++g_checks;
        if (!ok) {
            ++g_fail;
            std::printf("FAIL: %s (n=%d, m=%zu), %s: %s\n", name, g.n, g.edges.size(), alg, what);
        }
    };
    const mst::Result ref = mst::prim_forest(g.n, g.edges);
    mst::Workspace ws(g.n);
    std::vector<mst::Edge> buf;
    std::vector<int> picked[kAlgs];
    for (int a = 0; a < kAlgs; ++a) {
        const char* an = kAlgName[a];
        buf = g.edges;
        const mst::Result r = run_alg<false, true>(a, g.n, buf, ws);
        picked[a] = ws.picked;
        std::sort(picked[a].begin(), picked[a].end());
        check(r.weight == ref.weight, an, "weight differs from the Prim reference");
        check(r.count == ref.count, an, "edge count differs from the Prim reference");
        check(r.components == ref.components, an, "component count differs from the Prim reference");
        check(static_cast<int>(picked[a].size()) == r.count, an, "recorded edges != edge count");
        check(is_forest(g, picked[a], r.weight), an, "chosen edges are not an acyclic set of the stated weight");
        buf = g.edges;
        const mst::Result rc = run_alg<true, false>(a, g.n, buf, ws);
        check(same(rc, r), an, "counting variant gives a different result");
    }
    check(picked[0] == picked[1], kAlgName[1], "edge set differs from Kruskal");
    check(picked[0] == picked[2], kAlgName[2], "edge set differs from Kruskal");
    if (brute) check(ref.weight == brute_force_weight(g), "prim", "weight differs from brute force");
}

// Произвольный (возможно несвязный) мультиграф с петлями — для малых проверок.
static mst::Graph random_tiny(int n, int m, std::uint32_t wmax, gen::Rng& rng) {
    mst::Graph g;
    g.n = n;
    for (int i = 0; i < m; ++i) {
        const int u = static_cast<int>(rng() % static_cast<std::uint64_t>(n));
        const int v = static_cast<int>(rng() % static_cast<std::uint64_t>(n));
        g.edges.push_back({u, v, gen::random_weight(rng, wmax), i});
    }
    return g;
}

static mst::Graph star(int n, gen::Rng& rng) {
    mst::Graph g;
    g.n = n;
    for (int i = 1; i < n; ++i) g.edges.push_back({0, i, gen::random_weight(rng, 1000000u), i - 1});
    return g;
}

static int run_tests() {
    gen::Rng rng(12345);

    // 1. Малые графы (0..8 вершин, до 14 рёбер, возможны петли, кратные рёбра,
    //    несвязность): сравнение с полным перебором.
    for (int n = 0; n <= 8; ++n) {
        for (int rep = 0; rep < 150; ++rep) {
            for (std::uint32_t wmax : {3u, 1000u}) {
                const int m = (n == 0) ? 0 : static_cast<int>(rng() % 15);
                check_graph("tiny", random_tiny(n, m, wmax, rng), true);
            }
        }
    }

    // 2. Случайные связные графы разной плотности и с разным числом одинаковых весов.
    for (int n : {20, 100, 500, 2000}) {
        const long long pairs = 1LL * n * (n - 1) / 2;
        std::vector<long long> ms = {n - 1, 2LL * n, 8LL * n, pairs / 4};
        if (n <= 100) ms.push_back(pairs);
        for (long long m : ms) {
            for (std::uint32_t wmax : {1u, 5u, 1000000u}) {
                check_graph("random connected", gen::random_connected(n, m, wmax, rng), false);
            }
        }
    }

    // 3. Несвязные графы (лес из нескольких компонент).
    for (int m : {50, 150, 290}) {
        for (std::uint32_t wmax : {3u, 1000u}) {
            check_graph("disconnected", random_tiny(300, m, wmax, rng), false);
        }
    }

    // 4. Специальные структуры.
    check_graph("single vertex", gen::grid(1, 10u, rng), false);
    check_graph("two vertices, no edges", random_tiny(2, 0, 10u, rng), false);
    check_graph("grid 7x7", gen::grid(7, 1000u, rng), false);
    check_graph("grid 30x30", gen::grid(30, 1000000u, rng), false);
    check_graph("star", star(1000, rng), false);
    for (int n : {1, 2, 3, 1000, 1024, 4096}) check_graph("path ruler", gen::path_ruler(n, rng), false);

    // 5. Крупные графы.
    check_graph("large sparse", gen::random_connected(100000, 200000, 1000000u, rng), false);
    check_graph("large grid", gen::grid(300, 1000000u, rng), false);

    std::printf("Checks: %ld, failures: %ld\n", g_checks, g_fail);
    return g_fail == 0 ? 0 : 1;
}

// ===========================================================================
// Эксперимент
// ===========================================================================

template <int ALG>
static double timed(int n, std::vector<mst::Edge>& e, mst::Workspace& ws, mst::Result& out) {
    const auto t0 = clk::now();
    if constexpr (ALG == 0) out = mst::kruskal<false, false>(n, e, ws);
    else if constexpr (ALG == 1) out = mst::boruvka<false, false>(n, e, ws);
    else out = mst::boruvka_filter<false, false>(n, e, ws);
    const auto t1 = clk::now();
    return std::chrono::duration<double, std::nano>(t1 - t0).count();
}

static mst::Graph make_sparse(int n, gen::Rng& r) { return gen::random_connected(n, 2LL * n, 1000000u, r); }
static mst::Graph make_medium(int n, gen::Rng& r) { return gen::random_connected(n, 8LL * n, 1000000u, r); }
static mst::Graph make_dense(int n, gen::Rng& r) { return gen::random_connected(n, 1LL * n * (n - 1) / 8, 1000000u, r); }
static mst::Graph make_complete(int n, gen::Rng& r) { return gen::random_connected(n, 1LL * n * (n - 1) / 2, 1000000u, r); }
static mst::Graph make_grid(int n, gen::Rng& r) {
    return gen::grid(static_cast<int>(std::lround(std::sqrt(static_cast<double>(n)))), 1000000u, r);
}
static mst::Graph make_ties(int n, gen::Rng& r) { return gen::random_connected(n, 2LL * n, 10u, r); }
static mst::Graph make_ruler(int n, gen::Rng& r) { return gen::path_ruler(n, r); }

struct Family {
    const char* name;
    std::vector<int> sizes;  // число вершин
    mst::Graph (*make)(int, gen::Rng&);
    int max_sets;            // верхняя граница числа графов на размер
};

// Число графов на каждый размер: больше для малых графов, не меньше 100 для крупных.
static int sets_for(long long m, int cap, bool quick) {
    int s = 100;
    if (m <= 5000) s = 1000;
    else if (m <= 20000) s = 500;
    else if (m <= 100000) s = 200;
    s = std::min(s, cap);
    return quick ? std::max(3, s / 20) : s;
}

static double median_of(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const std::size_t k = v.size();
    return (k % 2 == 1) ? v[k / 2] : 0.5 * (v[k / 2 - 1] + v[k / 2]);
}

struct Cell {
    std::vector<double> t;
    double cmp = 0, finds = 0, hops = 0, scans = 0, phases = 0;
    long counted = 0;
};

static int run_bench(bool quick) {
    const std::vector<Family> families = {
        {"sparse", {100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000}, make_sparse, 1000},
        {"medium", {100, 200, 500, 1000, 2000, 5000, 10000, 20000}, make_medium, 1000},
        {"dense", {50, 100, 200, 500, 1000, 1500}, make_dense, 1000},
        {"complete", {20, 50, 100, 200, 400, 700}, make_complete, 1000},
        {"grid", {100, 400, 1600, 6400, 25600, 102400}, make_grid, 1000},
        {"ties", {100, 200, 500, 1000, 2000, 5000, 10000, 20000}, make_ties, 1000},
        {"path_ruler", {128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536}, make_ruler, 200},
    };

    // Накладные расходы самого таймера (пара вызовов clk::now()).
    {
        double s = 0;
        const int reps = 2000000;
        for (int i = 0; i < reps; ++i) {
            const auto t0 = clk::now();
            const auto t1 = clk::now();
            s += std::chrono::duration<double, std::nano>(t1 - t0).count();
        }
        std::printf("# timer_overhead_ns=%.2f\n", s / reps);
    }
    std::printf("type,n,m,alg,runs,mean_ns,median_ns,sd_ns,mean_cmp,mean_find,mean_hops,mean_scans,mean_phases\n");

    double (*const kTimed[kAlgs])(int, std::vector<mst::Edge>&, mst::Workspace&, mst::Result&) = {
        timed<0>, timed<1>, timed<2>};

    gen::Rng rng(2026);
    std::vector<mst::Edge> buf;
    std::vector<int> junk(512);
    long bad = 0;

    // Прогрев процессора и кэшей.
    {
        const mst::Graph g = make_sparse(1000, rng);
        mst::Workspace ws(g.n);
        for (int i = 0; i < 200; ++i) {
            for (int a = 0; a < kAlgs; ++a) {
                buf = g.edges;
                bad += (run_alg<false, false>(a, g.n, buf, ws).count < 0);  // результат используется, чтобы вызов не был удалён
            }
        }
    }

    for (const Family& f : families) {
        for (int n : f.sizes) {
            mst::Graph g = f.make(n, rng);
            const long long m = static_cast<long long>(g.edges.size());
            const int sets = sets_for(m, f.max_sets, quick);
            mst::Workspace ws(g.n);
            Cell cell[kAlgs];
            for (Cell& c : cell) c.t.reserve(static_cast<std::size_t>(sets));

            for (int idx = 0; idx < sets; ++idx) {
                if (idx > 0) g = f.make(n, rng);
                const mst::Result ref = mst::prim_forest(g.n, g.edges);

                // Замер времени: каждый алгоритм получает свежую копию одного и того же графа.
                // Порядок алгоритмов для каждого графа случаен, а перед каждым запуском
                // сортируется посторонний массив: так запуск предыдущего алгоритма
                // меньше влияет на состояние предсказателя переходов и кэша.
                int order[kAlgs] = {0, 1, 2};
                std::shuffle(order, order + kAlgs, rng);
                for (int k = 0; k < kAlgs; ++k) {
                    const int alg = order[k];
                    for (int& x : junk) x = static_cast<int>(rng() >> 33);
                    std::sort(junk.begin(), junk.end());
                    buf = g.edges;
                    mst::Result r;
                    cell[alg].t.push_back(kTimed[alg](g.n, buf, ws, r));
                    if (!same(r, ref)) ++bad;
                }

                // Подсчёт операций: отдельный прогон на тех же данных.
                for (int alg = 0; alg < kAlgs; ++alg) {
                    buf = g.edges;
                    const mst::Result rc = run_alg<true, false>(alg, g.n, buf, ws);
                    if (!same(rc, ref)) ++bad;
                    Cell& c = cell[alg];
                    c.cmp += static_cast<double>(rc.st.cmp);
                    c.finds += static_cast<double>(rc.st.finds);
                    c.hops += static_cast<double>(rc.st.hops);
                    c.scans += static_cast<double>(rc.st.scans);
                    c.phases += static_cast<double>(rc.st.phases);
                    c.counted += 1;
                }
            }

            for (int alg = 0; alg < kAlgs; ++alg) {
                const Cell& c = cell[alg];
                const double cnt = static_cast<double>(c.counted);
                double sum = 0;
                for (double x : c.t) sum += x;
                const double mean = sum / static_cast<double>(c.t.size());
                double ss = 0;
                for (double x : c.t) ss += (x - mean) * (x - mean);
                const double sd = std::sqrt(ss / static_cast<double>(std::max<std::size_t>(1, c.t.size() - 1)));
                std::printf("%s,%d,%lld,%s,%zu,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.2f\n", f.name, g.n, m,
                            kAlgName[alg], c.t.size(), mean, median_of(c.t), sd, c.cmp / cnt, c.finds / cnt,
                            c.hops / cnt, c.scans / cnt, c.phases / cnt);
            }
            std::fflush(stdout);
            std::fprintf(stderr, "done: %s n=%d m=%lld (%d graphs)\n", f.name, g.n, m, sets);
        }
    }
    std::fprintf(stderr, "Finished. Errors: %ld\n", bad);
    return bad == 0 ? 0 : 2;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::strcmp(argv[1], "test") == 0) return run_tests();
    if (argc >= 2 && std::strcmp(argv[1], "bench") == 0) {
        const bool quick = (argc >= 3 && std::strcmp(argv[2], "--quick") == 0);
        return run_bench(quick);
    }
    std::printf("Usage:\n  mst test\n  mst bench > results.csv\n  mst bench --quick > quick.csv\n");
    return 1;
}
