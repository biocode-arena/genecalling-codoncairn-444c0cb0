#ifndef CODONCAIRN_CODING_HPP
#define CODONCAIRN_CODING_HPP

#include "sequence.hpp"
#include <cmath>
#include <numeric>

struct Counts {
    std::array<double, 4096> pairs{};
    std::array<double, 64> single{};

    void add(uint16_t word, double weight = 1.0) {
        if (word >= Sequence::invalid) return;
        single[word & 63] += weight;
        if (word < Sequence::no_context) pairs[word] += weight;
    }

    Counts& operator+=(const Counts& other) {
        for (int i = 0; i < 4096; ++i) pairs[i] += other.pairs[i];
        for (int i = 0; i < 64; ++i) single[i] += other.single[i];
        return *this;
    }
};

struct Coding {
    std::array<float, 64> single{};
    std::array<float, 4096> pairs{};
    std::array<float, 64> reduced{};
    std::array<float, 4096> gap_pairs{};
    std::array<float, 64> gap_single{};
    std::array<float, 64> termination{};
    bool has_gaps = false;

    Coding() = default;
    Coding(const Counts& coding, const Counts& background, Stops code) {
        auto frequency = [code](const Counts& counts) {
            std::array<double, 64> freq{};
            double total = 0.0;
            for (int c = 0; c < 64; ++c) {
                freq[c] = is_stop(c, code) ? 0.0 : counts.single[c] + 1.0;
                total += freq[c];
            }
            for (double& value : freq) value /= total;
            return freq;
        };

        const auto outside = frequency(background);
        auto inside = frequency(coding);
        const double samples = std::accumulate(coding.single.begin(), coding.single.end(), 0.0);
        const double smoothing = 110.0 / (samples + 110.0);
        for (int c = 0; c < 64; ++c)
            inside[c] = (1.0 - smoothing) * inside[c] + smoothing * outside[c];

        // The reduced contrast shares synonymous counts and therefore
        // depends less on which synonymous triplets a gene uses.
        constexpr char amino[] = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
        std::array<double, 26> amino_inside{}, amino_outside{};
        std::array<double, 16> leading_inside{}, leading_outside{};
        for (int c = 0; c < 64; ++c) {
            if (is_stop(c, code)) continue;
            single[c] = std::log(inside[c] / outside[c]);
            const int a = (amino[c] == '*' ? 'X' : amino[c]) - 'A';
            amino_inside[a] += inside[c];
            amino_outside[a] += outside[c];
            leading_inside[c >> 2] += inside[c];
            leading_outside[c >> 2] += outside[c];
        }
        for (int c = 0; c < 64; ++c) {
            if (is_stop(c, code)) continue;
            const int a = (amino[c] == '*' ? 'X' : amino[c]) - 'A';
            const double amino_score = std::log(amino_inside[a] / amino_outside[a]);
            const double leading_score = std::log(leading_inside[c >> 2] / leading_outside[c >> 2]);
            reduced[c] = 0.6 * amino_score + 0.4 * leading_score;
        }

        // A prior over the crossing dinucleotide shares data across all
        // 64 preceding codons before adding a full codon-pair correction.
        auto contexts = [code](const Counts& counts, const std::array<double, 64>& freq,
                               double shrink) {
            std::array<double, 4096> result{};
            std::array<std::array<double, 64>, 4> edge{};
            for (int a = 0; a < 64; ++a)
                for (int b = 0; b < 64; ++b)
                    if (!is_stop(b, code)) edge[a & 3][b] += counts.pairs[64 * a + b];
            for (auto& row : edge) {
                const double n = std::accumulate(row.begin(), row.end(), 0.0);
                for (int b = 0; b < 64; ++b)
                    row[b] = (row[b] + 160.0 * freq[b]) / (n + 160.0);
            }
            for (int a = 0; a < 64; ++a) {
                double n = 0.0;
                for (int b = 0; b < 64; ++b)
                    if (!is_stop(b, code)) n += counts.pairs[64 * a + b];
                for (int b = 0; b < 64; ++b) {
                    if (!is_stop(b, code))
                        result[64 * a + b] = (counts.pairs[64 * a + b]
                            + shrink * edge[a & 3][b]) / (n + shrink);
                }
            }
            return result;
        };
        const auto inside_context = contexts(coding, inside, 200.0);
        const auto outside_context = contexts(background, outside, 120.0);
        for (int c = 0; c < 4096; ++c)
            if (!is_stop(c & 63, code))
                pairs[c] = std::log(inside_context[c] / outside_context[c]);
    }

    void fit_termination(const std::array<double, 64>& observed, const Counts& background,
                         Stops code) {
        double used = 0.0, available = 0.0;
        for (int c : {taa, tag, tga}) {
            if (!is_stop(c, code)) continue;
            used += observed[c];
            available += background.single[c] + 1.0;
        }
        if (used < 60.0) return;
        const double reliability = 0.85 * used / (used + 80.0);
        for (int c : {taa, tag, tga}) {
            if (!is_stop(c, code)) continue;
            const double expected = (background.single[c] + 1.0) / available;
            const double frequency = (observed[c] + 26.0 * expected) / (used + 26.0);
            termination[c] = std::clamp(reliability * std::log(frequency / expected), -1.4, 1.4);
        }
    }

    void fit_gaps(const Counts& gaps, const Counts& background, Stops code) {
        const double n = std::accumulate(gaps.single.begin(), gaps.single.end(), 0.0);
        if (n < 500.0) return;
        const Coding contrast(gaps, background, code);
        const float reliability = n / (n + 4500.0);
        for (int i = 0; i < 4096; ++i) gap_pairs[i] = reliability * contrast.pairs[i];
        for (int i = 0; i < 64; ++i) gap_single[i] = reliability * contrast.single[i];
        has_gaps = true;
    }

    float gap_score(uint16_t word) const {
        return word < Sequence::no_context ? gap_pairs[word] : gap_single[word & 63];
    }

    float score(uint16_t word) const {
        if (word < Sequence::no_context) return pairs[word];
        if (word < Sequence::invalid) return single[word & 63];
        return 0;
    }
};

inline void count_gene(Counts& counts, const Contig& contig, const Gene& gene,
                       int trim, double weight = 1.0) {
    const auto& seq = contig.oriented[gene.strand];
    const int first = gene.start(contig.size()) + trim * 3;
    const int last = gene.end(contig.size()) - std::max(1, trim) * 3;
    for (int p = first; p < last; p += 3) counts.add(seq.windows[p + 2], weight);
}

inline void count_intergenic(Counts& counts, const Contig& contig,
                             const std::vector<Gene>& calls) {
    for (size_t j = 1; j < calls.size(); ++j) {
        const auto& before = calls[j - 1];
        const auto& after = calls[j];
        const int gap = after.left - before.right;
        if (gap < 18 || gap > 165 || before.score < 7.0f || after.score < 7.0f) continue;
        for (int strand = 0; strand < 2; ++strand) {
            const auto& seq = contig.oriented[strand];
            const int first = strand ? contig.size() - after.left : before.right;
            for (int p = first + 5; p < first + gap; ++p)
                counts.add(seq.windows[p]);
        }
    }
}

inline float seed_priority(const Contig& contig, const Sequence& seq, int p, int end) {
    const float length = end - p;
    const float gc_weight = std::clamp((contig.gc - 0.43f) * 5.5f, 0.0f, 1.0f);
    if (gc_weight == 0.0f) return length;

    // In GC-rich DNA, the third position can accept many substitutions
    // without changing amino acid identity. The second position has less
    // freedom. Use the expected phasing only to disambiguate seed ORFs.
    std::array<int, 3> gc{};
    int contrast = 0;
    for (int i = p + 3; i < end - 3; i += 3) {
        const int codon = seq.triplet(i);
        const int first = codon >> 4;
        const int second = (codon >> 2) & 3;
        const int third = codon & 3;
        gc[0] += first == 1 || first == 2;
        gc[1] += second == 1 || second == 2;
        gc[2] += third == 1 || third == 2;
        contrast += (first == 2) - (second == 2);
    }
    const float biased = 0.40f * gc[0] + gc[2] - 1.40f * gc[1] + 0.28f * contrast;
    const float effect = std::clamp(10.0f * biased / length, -0.61f, 1.25f);
    return length * (1.0f + gc_weight * effect);
}

inline std::vector<Gene> seed_genes(const Contig& contig, Stops code) {
    const int n = contig.size();
    std::vector<Gene> proposals;
    const int min_seed = std::clamp(n / 3, 123, n >= 100000 ? 405 : 285);
    for (int strand = 0; strand < 2; ++strand) {
        const auto& seq = contig.oriented[strand];
        open_frames(seq, code, [&](int from, int stop, bool open_start, bool open_stop) {
            if (stop - from < min_seed) return;
            int p = from;
            if (!open_start) {
                while (p < stop) {
                    const int kind = start_kind(seq.triplet(p));
                    if (kind >= 0 && kind < 3) break;
                    p += 3;
                }
            }
            if (stop - p < min_seed) return;
            const int end = stop + (open_stop ? 0 : 3);
            proposals.push_back(orient(p, end, n, strand, open_start, open_stop,
                                       seed_priority(contig, seq, p, end)));
        });
    }
    std::sort(proposals.begin(), proposals.end(), [](const Gene& a, const Gene& b) {
        return a.score > b.score;
    });
    std::vector<uint8_t> occupied(n);
    std::vector<Gene> seeds;
    for (const auto& gene : proposals) {
        const int overlap = std::accumulate(occupied.begin() + gene.left,
                                            occupied.begin() + gene.right, 0);
        if (overlap > std::min(75, gene.length() / 7)) continue;
        std::fill(occupied.begin() + gene.left, occupied.begin() + gene.right, 1);
        seeds.push_back(gene);
    }
    return seeds;
}

inline double seed_support(const std::vector<Gene>& genes) {
    double total = 0.0;
    for (const auto& gene : genes) {
        const int length = gene.length();
        // Several long ORFs are stronger evidence than a single giant one.
        total += length + 0.24 * std::min(1500, std::max(0, length - 510));
    }
    return total;
}

#endif
