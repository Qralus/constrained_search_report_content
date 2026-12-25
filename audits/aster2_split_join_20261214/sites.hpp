#pragma once

#include <array>
#include <cstddef>
#include <vector>

namespace pilot {

// Sum q(ij|kl) over all unordered pairs k,l distinct from i,j and each other.
// For one site CASTER factors as U(i,j)V(k,l) + V(i,j)U(k,l).
template<class Data>
std::vector<std::vector<double>> caster_affinity(Data const& data, std::size_t n) {
    using Counts = std::array<long double, 4>;
    struct Row {
        std::size_t id;
        Counts counts;
        long double self_u, self_v;
    };
    std::vector<std::vector<double>> result(n, std::vector<double>(n));
    std::vector<Row> rows;
    rows.reserve(n);
    for (auto const& block : data.elements) {
        auto kernel = [&](std::size_t x, std::size_t y) {
            const long double p = block.eqFreqs[x], q = block.eqFreqs[y];
            const long double h = p*p + q*q, w = (p+q)*(p+q);
            return [=](Counts const& a, Counts const& b) {
                return h*(a[x]+a[y])*(b[x]+b[y]) - w*(a[x]*b[x]+a[y]*b[y]);
            };
        };
        auto U = kernel(0, 2), V = kernel(1, 3);
        for (std::size_t s = 0; s < static_cast<std::size_t>(block.nPos); ++s) {
            rows.clear();
            Counts total{};
            long double diag_u = 0, diag_v = 0;
            for (std::size_t i = 0; i < n; ++i) {
                if (!block.hasTaxon(i)) continue;
                auto const& observed = block.cnts[block.taxon2row[i]][s];
                Counts c{};
                for (std::size_t b = 0; b < 4; ++b) {
                    c[b] = observed[b];
                    total[b] += c[b];
                }
                if (c[0]+c[1]+c[2]+c[3] == 0) continue;
                rows.push_back({i, c, U(c,c), V(c,c)});
                diag_u += rows.back().self_u;
                diag_v += rows.back().self_v;
            }
            if (rows.size() < 4) continue;
            for (std::size_t a = 0; a < rows.size(); ++a) {
                auto const& i = rows[a];
                for (std::size_t b = 0; b < a; ++b) {
                    auto const& j = rows[b];
                    Counts rest{};
                    for (std::size_t t = 0; t < 4; ++t)
                        rest[t] = total[t] - i.counts[t] - j.counts[t];
                    // Remove all within-species products, including different copies.
                    auto sum_u = (U(rest,rest) - diag_u + i.self_u + j.self_u) / 2;
                    auto sum_v = (V(rest,rest) - diag_v + i.self_v + j.self_v) / 2;
                    result[i.id][j.id] += static_cast<double>(
                        U(i.counts,j.counts)*sum_v + V(i.counts,j.counts)*sum_u);
                }
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j) result[j][i] = result[i][j];
    return result;
}

inline std::vector<std::vector<double>> sister_affinity(
        sister::Color::SharedConstData const& data, std::size_t n) {
    std::vector<std::vector<double>> result(n, std::vector<double>(n));
    auto pairs = [](double count) { return count * (count-1) / 2; };
    for (auto const& element : data.elements) {
        if (element.nType <= 1) continue;
        std::vector<std::vector<std::size_t>> groups(element.nType);
        for (std::size_t i = 0; i < n && i < element.alleleType.size(); ++i) {
            auto type = element.alleleType[i];
            if (type >= 0) groups[type].push_back(i);
        }
        double total = 0;
        for (auto const& group : groups) total += pairs(group.size());
        for (auto const& group : groups) {
            // Only XX|YY with X != Y counts. Exclude the all-equal constant.
            double weight = total - pairs(group.size());
            if (!weight) continue;
            for (std::size_t a = 0; a < group.size(); ++a)
                for (std::size_t b = 0; b < a; ++b)
                    result[group[a]][group[b]] += weight;
        }
    }
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j) result[j][i] = result[i][j];
    return result;
}

}  // namespace pilot
