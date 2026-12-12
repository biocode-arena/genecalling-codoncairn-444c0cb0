#ifndef CODONCAIRN_STARTS_HPP
#define CODONCAIRN_STARTS_HPP

#include "sequence.hpp"
#include <cmath>
#include <numeric>

constexpr int start_classes = 4;
constexpr std::array<int, 12> initiation_offsets{
    -6, -5, -4, -3, -2, -1, 3, 4, 5, 6, 7, 8
};

inline int motif_bin(int gap) {
    if (gap <= 6) return 0;
    if (gap <= 10) return 1;
    if (gap <= 15) return 2;
    return 3;
}

inline int upstream_word(const Sequence& seq, int start, int gap) {
    const int p = start - gap - 1;
    if (p < 5) return -1;
    const auto word = seq.windows[p];
    return word < Sequence::no_context ? word : -1;
}

struct StartCounts {
    std::array<double, start_classes> codons{};
    std::array<std::array<double, 256>, 4> motif{};
    std::array<std::array<double, 4>, initiation_offsets.size()> context{};

    void add(const Contig& contig, int strand, int start, double weight) {
        const auto& seq = contig.oriented[strand];
        const int initiation = start_kind(seq.triplet(start));
        if (initiation < 0) return;
        codons[initiation] += weight;
        for (int gap = 3; gap <= 30; ++gap) {
            const int word = upstream_word(seq, start, gap);
            if (word >= 0) motif[motif_bin(gap)][word & 255] += weight;
        }
        for (size_t j = 0; j < initiation_offsets.size(); ++j) {
            const int p = start + initiation_offsets[j];
            if (p < 0 || p >= contig.size()) continue;
            const int base = seq.base(p);
            if (base < 4) context[j][base] += weight;
        }
    }
};

struct Starts {
    static constexpr std::array<float, start_classes> initial{0.6f, -0.5f, -0.85f, -3.8f};
    std::array<float, start_classes> weight = initial;
    std::array<std::array<float, 256>, 4> motif{};
    std::array<std::array<float, 4>, initiation_offsets.size()> context{};
    float learned = 0.0f;

    void fit(const StartCounts& positive, const StartCounts& negative) {
        const double total = std::accumulate(positive.codons.begin(), positive.codons.end(), 0.0);
        const double decoys = std::accumulate(negative.codons.begin(), negative.codons.end(), 0.0);
        if (total < 20 || decoys < 12) return;
        learned = total / (total + 45);
        constexpr std::array<double, start_classes> codon_prior{38, 7, 6, 0.55};
        for (int k = 0; k < start_classes; ++k) {
            const double observed = (positive.codons[k] + codon_prior[k]) / (total + 51.55);
            const double expected = (negative.codons[k] + 24.0 / start_classes) / (decoys + 24.0);
            const float estimate = std::clamp(static_cast<float>(std::log(observed / expected)),
                                               -3.5f, 1.5f);
            weight[k] = 0.5f * weight[k] + 0.5f * estimate;
        }
        for (size_t bin = 0; bin < motif.size(); ++bin) {
            const auto& foreground = positive.motif[bin];
            const auto& background = negative.motif[bin];
            const double n_fg = std::accumulate(foreground.begin(), foreground.end(), 0.0);
            const double n_bg = std::accumulate(background.begin(), background.end(), 0.0);
            for (int w = 0; w < 256; ++w) {
                const double q = (background[w] + 1.0) / (n_bg + 256.0);
                const double p = (foreground[w] + 400.0 * q) / (n_fg + 400.0);
                const double evidence = std::log(p / q);
                const double relevance = foreground[w] / (foreground[w] + 6.0);
                motif[bin][w] = 1.23 * relevance * std::clamp(evidence, -1.0, 3.2);
            }
        }
        for (size_t j = 0; j < context.size(); ++j) {
            const auto& foreground = positive.context[j];
            const auto& background = negative.context[j];
            const double n_fg = std::accumulate(foreground.begin(), foreground.end(), 0.0);
            const double n_bg = std::accumulate(background.begin(), background.end(), 0.0);
            for (int b = 0; b < 4; ++b) {
                const double q = (background[b] + 3.0) / (n_bg + 12.0);
                const double p = (foreground[b] + 40.0 * q) / (n_fg + 40.0);
                context[j][b] = 0.65 * std::clamp(std::log(p / q), -1.2, 1.2);
            }
        }
    }

    float score(const Contig& contig, int strand, int p, int kind, bool use_learned) const {
        if (kind < 0) return -0.6f;
        const auto& seq = contig.oriented[strand];
        float generic_rbs = 0.0f;
        for (int gap = 4; gap <= 13; ++gap) {
            const int word = upstream_word(seq, p, gap);
            if (word < 0) continue;
            constexpr int aggagg = 650;
            const int difference = word ^ aggagg;
            const int mismatch = __builtin_popcount((difference | (difference >> 1)) & 1365);
            generic_rbs = std::max(generic_rbs,
                2.15f - 0.60f * mismatch - 0.10f * std::abs(gap - 7));
        }
        if (!use_learned || learned == 0.0f) return initial[kind] + generic_rbs;

        float short_motif = 0.0f, distant_motif = 0.0f;
        for (int gap = 3; gap <= 28; gap += gap < 16 ? 1 : 2) {
            const int word = upstream_word(seq, p, gap);
            if (word < 0) continue;
            const float value = motif[motif_bin(gap)][word & 255];
            if (gap <= 15) short_motif = std::max(short_motif, value);
            else distant_motif = std::max(distant_motif, value);
        }
        float local = 0.0f;
        for (size_t j = 0; j < context.size(); ++j) {
            const int at = p + initiation_offsets[j];
            if (at < 0 || at >= contig.size()) continue;
            const int base = seq.base(at);
            if (base < 4) local += context[j][base];
        }
        const float enriched = std::max(short_motif - 0.55f, 0.65f * distant_motif - 0.7f);
        const float signal = std::max(0.7f * generic_rbs, enriched);
        return weight[kind] + signal + learned * std::clamp(local, -2.0f, 2.0f);
    }
};

inline void observe_starts(StartCounts& positive, StartCounts& negative,
                           const Contig& contig, const Gene& gene) {
    if (gene.partial_start || gene.length() < 225 || gene.score < 8.0f) return;
    const int start = gene.start(contig.size());
    if (start < 18) return;
    const int limit = std::min(gene.end(contig.size()) - 54, start + 240);
    const auto& seq = contig.oriented[gene.strand];
    std::array<int, 3> decoy{};
    int n = 0;
    for (int p = start + 27; p < limit && n < 3; p += 3) {
        if (start_kind(seq.triplet(p)) >= 0) decoy[n++] = p;
    }
    if (!n) return;
    positive.add(contig, gene.strand, start, 1.0);
    for (int j = 0; j < n; ++j) negative.add(contig, gene.strand, decoy[j], 1.0 / n);
}

#endif
