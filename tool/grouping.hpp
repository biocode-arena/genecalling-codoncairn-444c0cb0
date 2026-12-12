#ifndef CODONCAIRN_GROUPING_HPP
#define CODONCAIRN_GROUPING_HPP

#include "sequence.hpp"
#include <cmath>
#include <numeric>

using Signature = std::array<float, 32>;
using Group = std::vector<size_t>;

inline int reverse_triplet(int c) {
    return ((c & 3) << 4 | (c & 12) | (c >> 4)) ^ 63;
}

inline std::array<int, 64> triplet_groups() {
    std::array<int, 64> group{};
    int next = 0;
    for (int i = 0; i < 64; ++i) {
        const int r = reverse_triplet(i);
        group[i] = r < i ? group[r] : next++;
    }
    return group;
}

inline Signature signature(const Contig& contig) {
    static const auto ids = triplet_groups();
    Signature frequency{};
    float total = 0;
    for (auto w : contig.oriented[0].windows) {
        if (w >= Sequence::invalid) continue;
        ++frequency[ids[w & 63]];
        ++total;
    }
    if (total > 0)
        for (auto& value : frequency) value /= total;
    return frequency;
}

inline float distance_squared(const Signature& a, const Signature& b) {
    float result = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        const float difference = a[i] - b[i];
        result += difference * difference;
    }
    return result;
}

struct CompositionClustering {
    const std::vector<Contig>& contigs;
    const std::vector<Signature>& features;
    size_t min_bases;

    size_t mass(const Group& group) const {
        size_t result = 0;
        for (size_t i : group) result += contigs[i].size();
        return result;
    }

    Signature centroid(const Group& group, size_t bases) const {
        Signature center{};
        for (size_t i : group)
            for (size_t j = 0; j < center.size(); ++j)
                center[j] += static_cast<float>(contigs[i].size()) * features[i][j];
        for (auto& v : center) v /= bases;
        return center;
    }

    std::array<Group, 2> divide(const Group& group) const {
        const size_t bases = mass(group);
        if (bases < 2 * min_bases || group.size() < 12) return {};
        const auto center = centroid(group, bases);
        Signature axis{};
        // Project onto the leading composition axis to initialize a
        // two-centroid fit. Longer fragments receive proportionate weight.
        for (size_t j = 0; j < axis.size(); ++j)
            axis[j] = static_cast<float>((j * 17 + 9) % 31) - 15.0f;
        for (int iteration = 0; iteration < 7; ++iteration) {
            Signature next{};
            for (size_t i : group) {
                Signature deviation;
                float projection = 0;
                for (size_t j = 0; j < axis.size(); ++j) {
                    deviation[j] = features[i][j] - center[j];
                    projection += deviation[j] * axis[j];
                }
                projection *= contigs[i].size();
                for (size_t j = 0; j < axis.size(); ++j)
                    next[j] += projection * deviation[j];
            }
            const float norm = std::sqrt(std::inner_product(next.begin(), next.end(),
                                                            next.begin(), 0.0f));
            if (norm <= 1e-7f) return {};
            for (size_t j = 0; j < axis.size(); ++j) axis[j] = next[j] / norm;
        }
        std::array<Group, 2> halves;
        for (size_t i : group) {
            float projection = 0;
            for (size_t j = 0; j < axis.size(); ++j)
                projection += (features[i][j] - center[j]) * axis[j];
            halves[projection > 0].push_back(i);
        }
        for (int iteration = 0; iteration < 9; ++iteration) {
            const size_t a = mass(halves[0]);
            const size_t b = bases - a;
            if (a < min_bases || b < min_bases) return {};
            const Signature first = centroid(halves[0], a);
            const Signature second = centroid(halves[1], b);
            if (distance_squared(first, second) < 0.010f + 5.5f * group.size() / bases)
                return {};
            std::array<Group, 2> assigned;
            for (size_t i : group) {
                const auto& feature = features[i];
                assigned[distance_squared(feature, first) > distance_squared(feature, second)]
                    .push_back(i);
            }
            if (assigned[0] == halves[0]) return halves;
            halves = std::move(assigned);
        }
        if (mass(halves[0]) < min_bases || mass(halves[1]) < min_bases) return {};
        return halves;
    }
};

inline std::vector<Group> group_contigs(const std::vector<Contig>& contigs) {
    Group all(contigs.size());
    std::iota(all.begin(), all.end(), size_t{0});
    size_t total = 0;
    int longest = 0;
    for (const auto& contig : contigs) {
        total += contig.size();
        longest = std::max(longest, contig.size());
    }
    if (contigs.size() < 12 || total < 100000 || longest > 0.55 * total) return {all};

    std::vector<Signature> features;
    features.reserve(contigs.size());
    Signature average{};
    for (const auto& contig : contigs) {
        features.push_back(signature(contig));
        for (size_t j = 0; j < average.size(); ++j)
            average[j] += features.back()[j] * contig.size() / total;
    }
    for (auto& v : average) v = 1.0f / std::sqrt(v + 0.012f);
    for (auto& feature : features)
        for (size_t j = 0; j < feature.size(); ++j)
            feature[j] *= average[j];

    CompositionClustering clustering{contigs, features, std::max<size_t>(45000, total / 85)};
    struct Split {
        std::array<Group, 2> children;
        float separation;
    };
    const auto propose = [&](const Group& parent) -> Split {
        auto children = clustering.divide(parent);
        if (children[0].empty()) return {std::move(children), 0.0f};
        const float a = clustering.mass(children[0]);
        const float b = clustering.mass(children[1]);
        const auto first = clustering.centroid(children[0], a);
        const auto second = clustering.centroid(children[1], b);
        return {std::move(children), distance_squared(first, second) * a * (b / (a + b))};
    };

    std::vector<Group> groups;
    std::vector<Split> proposals;
    groups.push_back(std::move(all));
    proposals.push_back(propose(groups.front()));
    while (groups.size() < 12) {
        const auto best = std::max_element(proposals.begin(), proposals.end(),
            [](const Split& a, const Split& b) { return a.separation < b.separation; });
        if (best->separation <= 0.0f) break;
        const size_t i = best - proposals.begin();
        groups[i] = std::move(best->children[0]);
        groups.push_back(std::move(best->children[1]));
        proposals[i] = propose(groups[i]);
        proposals.push_back(propose(groups.back()));
    }
    if (groups.size() == 1) return groups;
    for (int round = 0; round < 4; ++round) {
        std::vector<Signature> center;
        for (const auto& group : groups) center.push_back(clustering.centroid(group, clustering.mass(group)));
        std::vector<Group> assigned(groups.size());
        for (size_t i = 0; i < contigs.size(); ++i) {
            const auto nearest = std::min_element(center.begin(), center.end(),
                [&](const Signature& a, const Signature& b) {
                    return distance_squared(features[i], a) < distance_squared(features[i], b);
                });
            assigned[nearest - center.begin()].push_back(i);
        }
        const bool sparse = std::any_of(assigned.begin(), assigned.end(),
            [&](const Group& group) { return clustering.mass(group) < clustering.min_bases / 2; });
        if (sparse || assigned == groups) break;
        groups = std::move(assigned);
    }
    return groups;
}

#endif
