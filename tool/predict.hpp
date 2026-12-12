#ifndef CODONCAIRN_PREDICT_HPP
#define CODONCAIRN_PREDICT_HPP

#include "genetic.hpp"
#include "starts.hpp"
#include <tuple>

struct Tuning {
    float cutoff = 5.35f;
    float linkage = 1.0f;
    float reduced_penalty = 6.0f;
    float orientation = 1.6f;
    static constexpr float slope = 0.016f;
    static constexpr float short_cost = 0.018f;
    static constexpr float floor = -5.0f;
    static constexpr float gap_weight = 0.55f;
    static constexpr int max_overlap = 120;

    Tuning for_group(size_t bases) const {
        Tuning local = *this;
        const float small_group = std::clamp((250000.0f - bases) / 240000.0f, 0.0f, 1.0f);
        local.cutoff -= 2.5f * small_group;
        local.reduced_penalty -= 5.4f * small_group;
        local.orientation += 2.4f * small_group;
        local.linkage += 0.4f * small_group;
        return local;
    }
};

struct StrandContext {
    static constexpr int bin_width = 900;
    std::vector<float> bias;

    StrandContext() = default;
    StrandContext(int length, const std::vector<Gene>& anchors) {
        if (anchors.empty()) return;
        std::vector<std::array<float, 2>> mass((length + bin_width - 1) / bin_width);
        for (const auto& gene : anchors) {
            if (gene.score < 9.0f || gene.length() < 180) continue;
            for (int bin = gene.left / bin_width; bin <= (gene.right - 1) / bin_width; ++bin) {
                mass[bin][gene.strand] += std::min(gene.right, (bin + 1) * bin_width)
                    - std::max(gene.left, bin * bin_width);
            }
        }
        bias.resize(mass.size());
        for (int bin = 0; bin < static_cast<int>(mass.size()); ++bin) {
            std::array<float, 2> support{};
            for (int d = -3; d <= 3; ++d) {
                const int other = bin + d;
                if (other < 0 || other >= static_cast<int>(mass.size())) continue;
                const float weight = 1.0f - 0.21f * std::abs(d);
                for (int k = 0; k < 2; ++k) support[k] += weight * mass[other][k];
            }
            const float imbalance = (support[0] - support[1]) / (750.0f + support[0] + support[1]);
            bias[bin] = imbalance * std::abs(imbalance);
        }
    }

    float give(int pos, int strand) const {
        if (bias.empty()) return 0.0f;
        const auto bin = std::min(bias.size() - 1, static_cast<size_t>(pos / bin_width));
        return strand ? -bias[bin] : bias[bin];
    }
};

inline void append_candidates(std::vector<Gene>& genes, const Contig& contig, const Coding& model,
                              const Starts& starts, Stops code, const Tuning& tune,
                              const CodeBands& bands, const StrandContext& strand_context,
                              int lane, bool canonical_only) {
    const int n = contig.size();
    const float edge_prior = 0.75f + 2.55f * std::clamp((3500.0f - n) / 2000.0f, 0.0f, 1.0f);
    const int released = code == Stops::without_tag ? tag : tga;
    const int first_strand = lane < 0 ? 0 : lane / 3;
    const int last_strand = lane < 0 ? 2 : first_strand + 1;
    for (int strand = first_strand; strand < last_strand; ++strand) {
        const auto& seq = contig.oriented[strand];
        open_frames(seq, canonical_only ? Stops::standard : code,
            [&](int from, int stop, bool open_start, bool open_stop) {
            const int terminal = open_stop ? -1 : seq.triplet(stop);
            const float stop_score = terminal >= 0 ? model.termination[terminal] : 0.0f;
            float code_penalty = 0.0f;
            if (canonical_only) {
                if (terminal != released) return;
                const float canonical = bands.standard_support(strand ? n - stop - 3 : stop);
                if (canonical < 0.15f) return;
                code_penalty = 5.0f - 5.0f * canonical;
            }
            constexpr int min_length = 72;
            if (stop - from < min_length - 3) return;
            float body = 0, reduced = 0, intergenic = 0;
            const int end = stop + (open_stop ? 0 : 3);
            int upstream_starts = 0;
            for (int p = from; p + min_length <= end; p += 3) {
                const int kind = start_kind(seq.triplet(p));
                if (kind >= 0 && kind < 3) ++upstream_starts;
            }
            const size_t first_gene = genes.size();
            for (int p = stop - 3; p >= from; p -= 3) {
                const int length = end - p;
                if (length >= min_length) {
                    const int kind = start_kind(seq.triplet(p));
                    const bool partial = open_start && p == from && kind < 0;
                    if (kind >= 0 && kind < 3) --upstream_starts;
                    if (partial || kind >= 0) {
                        const float robust = 0.9f * reduced + 0.12f * body - tune.reduced_penalty;
                        const float body_score = std::max(body, robust);
                        const int midpoint = strand ? n - (p + end) / 2 : (p + end) / 2;
                        const float strand_score = tune.orientation * strand_context.give(midpoint, strand);
                        const float short_cost = std::max(0, 165 - length) * tune.short_cost;
                        const float start_order = 0.24f * std::min(6, upstream_starts);
                        const float edge_discount = partial || open_stop ? edge_prior : 0.0f;
                        const float gap_penalty = tune.gap_weight * std::max(0.0f, intergenic - 3.0f);
                        const float evidence = body_score + strand_score - tune.cutoff - short_cost
                            + tune.slope * length - start_order + edge_discount + stop_score - code_penalty - gap_penalty;
                        if (evidence + 2.75f > tune.floor) {
                            const float start_score = starts.score(contig, strand, p, partial ? -1 : kind, false);
                            const float score = evidence + start_score;
                            if (score > tune.floor)
                                genes.push_back(orient(p, end, n, strand, partial, open_stop, score));
                        }
                    }
                }
                const auto word = seq.windows[p + 2];
                body += model.score(word);
                reduced += model.reduced[word & 63];
                if (model.has_gaps) intergenic += model.gap_score(word);
                if (!canonical_only && bands.mixed() && seq.triplet(p) == released)
                    code_penalty += 11.0f * bands.standard_support(strand ? n - p - 3 : p);
            }
            if (first_gene == genes.size()) return;
            auto first = genes.begin() + first_gene;
            if (starts.learned > 0.0f && genes.size() - first_gene > 1) {
                const auto by_score = [](const Gene& a, const Gene& b) { return a.score < b.score; };
                const float old_best = std::max_element(first, genes.end(), by_score)->score;
                for (auto it = first; it != genes.end(); ++it) {
                    if (it->partial_start || it->score < old_best - 7.0f) continue;
                    const int p = it->start(n);
                    const int kind = start_kind(seq.triplet(p));
                    it->score += starts.score(contig, strand, p, kind, true)
                        - starts.score(contig, strand, p, kind, false);
                }
                const float new_best = std::max_element(first, genes.end(), by_score)->score;
                for (auto it = first; it != genes.end(); ++it) it->score += old_best - new_best;
            }
            // Keep the compact end of the start range as well as the
            // strongest starts when a long ORF offers many alternatives.
            constexpr size_t max_starts = 14;
            if (genes.size() - first_gene > max_starts) {
                std::nth_element(first + 1, first + max_starts, genes.end(),
                    [](const Gene& a, const Gene& b) { return a.score > b.score; });
                genes.resize(first_gene + max_starts);
            }
        }, lane < 0 ? -1 : lane % 3);
    }
}

inline std::vector<Gene> enumerate_genes(const Contig& contig, const Coding& model,
                                         const Starts& starts, Stops code, const Tuning& tune,
                                         const CodeBands& bands, const StrandContext& strand_context,
                                         int lane = -1) {
    std::vector<Gene> result;
    result.reserve(contig.size() / (lane < 0 ? 115 : 690) + 10);
    append_candidates(result, contig, model, starts, code, tune, bands, strand_context, lane, false);
    if (bands.mixed())
        append_candidates(result, contig, model, starts, code, tune, bands, strand_context, lane, true);
    return result;
}

inline std::vector<Gene> select_genes(std::vector<Gene> genes, const Tuning& tune) {
    std::sort(genes.begin(), genes.end(), [](const Gene& a, const Gene& b) {
        return std::tie(a.right, a.left, a.strand) < std::tie(b.right, b.left, b.strand);
    });
    const int n = static_cast<int>(genes.size());
    std::vector<int> earlier(n, -1), prefix(n + 1, -1);
    std::vector<float> best(n);
    for (int i = 0; i < n; ++i) {
        const auto& gene = genes[i];
        const int before = std::upper_bound(genes.begin(), genes.begin() + i, gene.left,
            [](int position, const Gene& g) { return position < g.right; }) - genes.begin();
        int prev = prefix[before];
        float gain = prev >= 0 ? best[prev] : 0;
        const int close = std::lower_bound(genes.begin(), genes.begin() + before, gene.left - 105,
            [](const Gene& g, int position) { return g.right < position; }) - genes.begin();
        for (int j = close; j < i; ++j) {
            const auto& neighbor = genes[j];
            const int overlap = neighbor.right - gene.left;
            if (overlap > tune.max_overlap) break;
            // Exclude nesting, which also excludes alternate starts at
            // the same stop on either strand.
            if (neighbor.left >= gene.left || neighbor.right >= gene.right) continue;
            const bool same_strand = gene.strand == neighbor.strand;
            float transition;
            if (overlap > 0) {
                if (overlap > 36 && overlap * 5 > 3 * std::min(gene.length(), neighbor.length()))
                    continue;
                const float penalty = 0.058f * overlap + 0.065f * std::max(0, overlap - 10)
                    + (same_strand ? 0.0f : 0.65f);
                const float coupled = (overlap == 1 || overlap == 4 || overlap == 8) ? 2.15f : 1.3f;
                transition = -penalty
                    + tune.linkage * (same_strand ? coupled : 0.0f);
            } else {
                const float gap = -overlap;
                const float linkage = std::max(0.0f, 1.0f - gap / 105.0f);
                transition = tune.linkage * (same_strand ? 1.85f : 0.45f) * linkage * linkage;
            }
            const float candidate = best[j] + transition;
            if (candidate > gain) {
                prev = j;
                gain = candidate;
            }
        }
        earlier[i] = prev;
        best[i] = gain + gene.score;
        const int old = prefix[i];
        prefix[i + 1] = best[i] > (old < 0 ? 0 : best[old]) ? i : old;
    }
    std::vector<Gene> chosen;
    for (int i = prefix[n]; i >= 0; i = earlier[i]) chosen.push_back(genes[i]);
    std::reverse(chosen.begin(), chosen.end());
    return chosen;
}

#endif
