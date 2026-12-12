#ifndef CODONCAIRN_GENETIC_HPP
#define CODONCAIRN_GENETIC_HPP

#include "coding.hpp"

struct CodeVotes {
    std::array<double, 3> upstream{};
    std::array<double, 3> bridge{};

    CodeVotes& operator+=(const CodeVotes& other) {
        for (int k = 0; k < 3; ++k) {
            upstream[k] += other.upstream[k];
            bridge[k] += other.bridge[k];
        }
        return *this;
    }

    double rate(int k) const {
        return bridge[k] / (upstream[k] + 4.0);
    }
};

inline int termination_kind(int word) {
    if (word == taa) return 0;
    if (word == tga) return 1;
    if (word == tag) return 2;
    return -1;
}

constexpr int vote_window = 9000;

inline std::vector<CodeVotes> continuity_votes(const Contig& contig, const Coding& model,
                                               const std::vector<Gene>& seeds) {
    const int n = contig.size();
    std::vector<uint8_t> seed_core(n);
    for (const auto& seed : seeds) {
        if (seed.length() < 255) continue;
        const int margin = std::min(96, seed.length() / 6);
        std::fill(seed_core.begin() + seed.left + margin, seed_core.begin() + seed.right - margin, 1);
    }
    std::vector<CodeVotes> result((n + vote_window - 1) / vote_window);
    constexpr int width = 23;
    constexpr int ring_mask = 63;
    for (int strand = 0; strand < 2; ++strand) {
        const auto& seq = contig.oriented[strand];
        for (int phase = 0; phase < 3; ++phase) {
            const int codons = (n - phase) / 3;
            if (codons <= 2 * width) continue;
            std::array<double, ring_mask + 1> scores{};
            std::array<std::array<int, 4>, ring_mask + 1> seen{};
            for (int end = 0, pos = phase; end < codons; ++end, pos += 3) {
                const auto word = seq.windows[pos + 2];
                const int triplet = word < Sequence::invalid ? word & 63 : -1;
                const int stop = termination_kind(triplet);
                const int current = (end + 1) & ring_mask;
                seen[current] = seen[end & ring_mask];
                if (triplet < 0) ++seen[current][3];
                if (stop >= 0) ++seen[current][stop];
                scores[current] = scores[end & ring_mask] + model.score(word);
                if (end < 2 * width) continue;

                const int p = pos - 3 * width;
                const int kind = termination_kind(seq.triplet(p));
                if (kind < 0) continue;
                const int center = (end - width) & ring_mask;
                const int left_edge = (end - 2 * width) & ring_mask;
                const int after_center = (center + 1) & ring_mask;
                bool compatible_left = seen[center][3] == seen[left_edge][3];
                for (int k = 0; k < 3; ++k)
                    if (k != kind && seen[center][k] != seen[left_edge][k]) compatible_left = false;
                if (!compatible_left) continue;
                const float left = scores[center] - scores[left_edge];
                const float u = std::clamp((left - 1.0f) / 5.0f, 0.0f, 1.0f);
                if (u <= 0) continue;
                const int coordinate = strand ? n - p - 2 : p + 1;
                auto& votes = result[coordinate / vote_window];
                const float reliability = seed_core[coordinate] ? 0.12f : 1.0f;
                votes.upstream[kind] += u * reliability;

                bool compatible_right = seen[current][3] == seen[after_center][3];
                for (int k = 0; k < 3; ++k)
                    if (k != kind && seen[current][k] != seen[after_center][k])
                        compatible_right = false;
                if (!compatible_right) continue;
                const float right = scores[current] - scores[after_center];
                const float d = std::clamp((right - 1.0f) / 5.0f, 0.0f, 1.0f);
                if (d <= 0) continue;
                float continuous = 1.0f;
                for (int offset = 1; offset <= 7; ++offset) {
                    const int start = start_kind(seq.triplet(p + 3 * offset));
                    if (start >= 0 && start < 3)
                        continuous = std::min(continuous, offset <= 3 ? 0.65f : 0.82f);
                }
                votes.bridge[kind] += u * d * continuous * reliability;
            }
        }
    }
    return result;
}

inline Stops strongest_reassignment(const CodeVotes& votes) {
    int best = 0;
    for (int k = 1; k <= 2; ++k) {
        if (votes.bridge[k] < 7.0 || votes.rate(k) < 0.22
            || votes.rate(k) < votes.rate(0) + 0.13) continue;
        if (!best || votes.rate(k) > votes.rate(best)) best = k;
    }
    return static_cast<Stops>(best);
}

inline Stops coverage_reassignment(const std::array<double, 3>& support,
                                    const CodeVotes& votes, size_t bases) {
    const int best = support[1] > support[2] ? 1 : 2;
    const int other = 3 - best;
    const double growth = (support[best] - support[0]) / std::max(1.0, static_cast<double>(bases));
    const double advantage = (support[best] - support[other]) / std::max(1.0, static_cast<double>(bases));
    if (growth > 0.13 && advantage > 0.065 && support[best] > support[0] + 1000.0)
        return static_cast<Stops>(best);
    if (growth > 0.055 && advantage > 0.02 && votes.bridge[best] > 2.2
        && votes.rate(best) > std::max(0.10, votes.rate(0) + 0.065))
        return static_cast<Stops>(best);
    return Stops::standard;
}

struct CodeBands {
    std::vector<float> canonical;

    bool mixed() const { return !canonical.empty(); }

    float standard_support(int pos) const {
        if (!mixed()) return 0.0f;
        const float coordinate = std::max(0.0f, (pos + 0.5f) / vote_window - 0.5f);
        const size_t bin = std::min(canonical.size() - 1, static_cast<size_t>(coordinate));
        if (bin + 1 == canonical.size()) return canonical[bin];
        const float fraction = coordinate - bin;
        return canonical[bin] * (1.0f - fraction) + canonical[bin + 1] * fraction;
    }
};

inline CodeBands code_bands(const std::vector<CodeVotes>& windows, const CodeVotes& group,
                             Stops code) {
    CodeBands result;
    const int k = static_cast<int>(code);
    if (code == Stops::standard || windows.size() < 4 || group.rate(k) < 0.18) return result;
    const double standard = std::clamp(group.rate(0) + 0.039, 0.06, 0.14);
    const double relaxed = std::clamp(group.rate(k) + 0.045, 0.23, 0.48);
    const double on = std::log(relaxed / standard);
    const double off = std::log((1.0 - relaxed) / (1.0 - standard));
    const size_t n = windows.size();
    std::vector<float> evidence(n);
    for (size_t i = 0; i < n; ++i) {
        const auto& vote = windows[i];
        evidence[i] = vote.bridge[k] * on + (vote.upstream[k] - vote.bridge[k]) * off;
    }

    // A switch costs evidence from several unbroken local reading frames.
    // The two states share the same underlying coding composition model.
    const float switch_penalty = windows.size() < 10 ? 2.4f : 4.0f;
    std::vector<std::array<uint8_t, 2>> previous(n);
    std::array<float, 2> state{-1.6f, 0.0f};
    for (size_t i = 0; i < n; ++i) {
        const bool into_standard = state[1] - switch_penalty > state[0];
        const bool into_relaxed = state[0] - switch_penalty > state[1];
        previous[i] = {static_cast<uint8_t>(into_standard), static_cast<uint8_t>(!into_relaxed)};
        state = {std::max(state[0], state[1] - switch_penalty),
                 std::max(state[1], state[0] - switch_penalty) + evidence[i] + 0.08f};
    }
    int best = state[1] + 1.6f >= state[0];
    result.canonical.resize(n);
    for (size_t i = n; i-- > 0;) {
        result.canonical[i] = best == 0 ? 1.0f : 0.0f;
        best = previous[i][best];
    }
    const float standard_windows = std::accumulate(result.canonical.begin(), result.canonical.end(), 0.0f);
    if (standard_windows == 0 || standard_windows == n) result.canonical.clear();
    return result;
}

#endif
