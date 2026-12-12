#ifndef CODONCAIRN_SEQUENCE_HPP
#define CODONCAIRN_SEQUENCE_HPP

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

constexpr int taa = 48, tag = 50, tga = 56;
constexpr int atg = 14, gtg = 46, ttg = 62;
constexpr int ata = 12, atc = 13, att = 15, ctg = 30;

enum class Stops { standard, without_tga, without_tag };

inline bool is_stop(int triplet, Stops code) {
    return triplet == taa || (triplet == tga && code != Stops::without_tga)
        || (triplet == tag && code != Stops::without_tag);
}

inline int start_kind(int triplet) {
    if (triplet == atg) return 0;
    if (triplet == gtg) return 1;
    if (triplet == ttg) return 2;
    if (triplet == ata || triplet == atc || triplet == att || triplet == ctg) return 3;
    return -1;
}

struct Sequence {
    // The low six bits encode the triplet ending here. For a valid six-base
    // window, the next six bits encode the preceding triplet.
    static constexpr uint16_t no_context = 4096;
    static constexpr uint16_t invalid = 8192;
    static constexpr uint16_t unknown = invalid | 4;
    std::vector<uint16_t> windows;

    explicit Sequence(const std::vector<uint8_t>& bases, bool reverse) {
        windows.resize(bases.size());
        unsigned word = 0;
        int span = 0;
        for (size_t pos = 0; pos < bases.size(); ++pos) {
            int base = reverse ? bases[bases.size() - 1 - pos] : bases[pos];
            if (base == 4) {
                span = 0;
                word = 0;
                windows[pos] = unknown;
                continue;
            }
            if (reverse) base ^= 3;
            word = ((word << 2) | base) & 4095;
            ++span;
            if (span >= 6) windows[pos] = word;
            else if (span >= 3) windows[pos] = no_context | (word & 63);
            else windows[pos] = invalid | base;
        }
    }

    int base(int position) const {
        const auto word = windows[position];
        return word == unknown ? 4 : word & 3;
    }

    int triplet(int start) const {
        const auto word = windows[start + 2];
        return word < invalid ? word & 63 : -1;
    }
};

struct Contig {
    std::string name;
    std::array<Sequence, 2> oriented;
    float gc = 0.0f;

    Contig(std::string name, std::vector<uint8_t> bases)
        : name(std::move(name)), oriented{Sequence(bases, false), Sequence(bases, true)} {
        int valid = 0, gc_bases = 0;
        for (uint8_t b : bases) {
            valid += b < 4;
            gc_bases += b == 1 || b == 2;
        }
        if (valid) gc = static_cast<float>(gc_bases) / valid;
    }

    int size() const { return static_cast<int>(oriented[0].windows.size()); }
};

inline std::vector<Contig> read_fasta(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open input: " + path);
    std::vector<Contig> contigs;
    std::vector<uint8_t> bases;
    std::string line, name;
    std::array<uint8_t, 256> alphabet;
    alphabet.fill(4);
    const std::string letters = "ACGT";
    for (unsigned i = 0; i < letters.size(); ++i) {
        alphabet[letters[i]] = i;
        alphabet[std::tolower(letters[i])] = i;
    }
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        if (line.front() == '>') {
            if (!name.empty()) contigs.emplace_back(std::move(name), std::move(bases));
            size_t begin = 1;
            while (begin < line.size() && std::isspace(static_cast<unsigned char>(line[begin]))) ++begin;
            if (begin == line.size()) throw std::runtime_error("FASTA header has no contig name");
            size_t end = begin;
            while (end < line.size() && !std::isspace(static_cast<unsigned char>(line[end]))) ++end;
            name = line.substr(begin, end - begin);
            bases.clear();
        } else {
            if (name.empty()) {
                if (std::all_of(line.begin(), line.end(),
                        [](unsigned char letter) { return std::isspace(letter); })) continue;
                throw std::runtime_error("Expected a FASTA header");
            }
            for (unsigned char letter : line)
                if (letter > ' ') bases.push_back(alphabet[letter]);
        }
    }
    if (!file.eof()) throw std::runtime_error("Error reading input: " + path);
    if (!name.empty()) contigs.emplace_back(std::move(name), std::move(bases));
    if (contigs.empty()) throw std::runtime_error("The input FASTA has no contigs");
    return contigs;
}

struct Gene {
    // Half-open coordinates, left to right on the input contig.
    int left, right;
    uint8_t strand;
    bool partial_start, partial_stop;
    float score;

    int length() const { return right - left; }
    int start(int n) const { return strand ? n - right : left; }
    int end(int n) const { return strand ? n - left : right; }
};

inline Gene orient(int start, int end, int n, int strand,
                   bool partial_start, bool partial_stop, float score = 0) {
    if (!strand)
        return {start, end, 0, partial_start, partial_stop, score};
    return {n - end, n - start, 1, partial_start, partial_stop, score};
}

template<typename Callback>
inline void open_frames(const Sequence& seq, Stops code, Callback callback, int lane = -1) {
    const int n = static_cast<int>(seq.windows.size());
    const int first_phase = lane < 0 ? 0 : lane;
    const int last_phase = lane < 0 ? 3 : lane + 1;
    for (int phase = first_phase; phase < last_phase; ++phase) {
        int lower = phase;
        bool initial = true;
        int p = phase;
        for (; p + 2 < n; p += 3) {
            const int codon = seq.triplet(p);
            if (codon < 0 || is_stop(codon, code)) {
                if (p > lower && codon >= 0) callback(lower, p, initial, false);
                lower = p + 3;
                initial = false;
            }
        }
        if (p > lower) callback(lower, p, initial, true);
    }
}

#endif
