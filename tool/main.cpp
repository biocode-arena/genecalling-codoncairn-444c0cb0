#include "genetic.hpp"
#include "grouping.hpp"
#include "predict.hpp"

#include <atomic>
#include <cstdlib>
#include <iostream>
#include <thread>

template<typename Work>
void parallel(size_t count, unsigned threads, Work work) {
    threads = std::min<size_t>(threads, count);
    if (threads <= 1) {
        for (size_t i = 0; i < count; ++i) work(i);
        return;
    }
    std::atomic<size_t> next{0};
    auto worker = [&] {
        for (;;) {
            const size_t i = next.fetch_add(1, std::memory_order_relaxed);
            if (i >= count) return;
            work(i);
        }
    };
    std::vector<std::thread> pool;
    for (unsigned i = 1; i < threads; ++i) pool.emplace_back(worker);
    worker();
    for (auto& thread : pool) thread.join();
}

struct Profile {
    Stops code = Stops::standard;
    Counts background;
    Counts seed;
    Coding coding;
    Starts starts;
    CodeVotes votes;
    std::array<double, 3> support{};
    size_t bases = 0;
};

int run(const char* fasta, const char* gff, unsigned threads) {
    const auto contigs = read_fasta(fasta);
    const auto groups = group_contigs(contigs);
    std::vector<Profile> profiles(groups.size());
    std::vector<size_t> membership(contigs.size());
    std::vector<CodeBands> bands(contigs.size());
    for (size_t g = 0; g < groups.size(); ++g)
        for (size_t i : groups[g]) membership[i] = g;

    parallel(groups.size(), threads, [&](size_t g) {
        Profile& profile = profiles[g];
        std::vector<std::vector<Gene>> seeds;
        seeds.reserve(groups[g].size());
        for (size_t i : groups[g]) {
            const auto& contig = contigs[i];
            profile.bases += contig.size();
            for (const auto& seq : contig.oriented)
                for (const auto word : seq.windows) profile.background.add(word);
            seeds.push_back(seed_genes(contig, Stops::standard));
            profile.support[0] += seed_support(seeds.back());
            for (const auto& gene : seeds.back()) count_gene(profile.seed, contig, gene, 9);
        }
        profile.coding = Coding(profile.seed, profile.background, Stops::standard);
        std::vector<std::vector<CodeVotes>> windows;
        windows.reserve(groups[g].size());
        for (size_t j = 0; j < groups[g].size(); ++j) {
            windows.push_back(continuity_votes(contigs[groups[g][j]], profile.coding, seeds[j]));
            for (const auto& window : windows.back()) profile.votes += window;
        }
        profile.code = strongest_reassignment(profile.votes);
        const bool uncertain = profile.support[0] < 0.86 * profile.bases
            || ((profile.votes.bridge[1] > 2.2 && profile.votes.rate(1) > 0.095)
                || (profile.votes.bridge[2] > 2.2 && profile.votes.rate(2) > 0.095));
        if (uncertain && (profile.code == Stops::standard || profile.support[0] > 0.85 * profile.bases)) {
            for (int option = 1; option <= 2; ++option) {
                for (size_t i : groups[g]) {
                    profile.support[option] += seed_support(seed_genes(contigs[i], static_cast<Stops>(option)));
                }
            }
            const Stops coverage = coverage_reassignment(profile.support, profile.votes, profile.bases);
            if (profile.code == Stops::standard) profile.code = coverage;
            const int option = static_cast<int>(profile.code);
            if (profile.code != Stops::standard && coverage == Stops::standard
                && profile.support[option] < profile.support[0] + 0.032 * profile.bases)
                profile.code = Stops::standard;
        }
        if (profile.code != Stops::standard) {
            for (size_t j = 0; j < groups[g].size(); ++j)
                bands[groups[g][j]] = code_bands(windows[j], profile.votes, profile.code);
        }
        if (profile.code != Stops::standard) {
            profile.seed = {};
            for (size_t i : groups[g])
                for (const auto& gene : seed_genes(contigs[i], profile.code))
                    count_gene(profile.seed, contigs[i], gene, 9);
            profile.coding = Coding(profile.seed, profile.background, profile.code);
        }
    });
    if (std::getenv("CODONCAIRN_STATS")) {
        for (size_t g = 0; g < groups.size(); ++g) {
            const auto& profile = profiles[g];
            std::cerr << "Group " << g + 1 << '/' << groups.size() << ", " << groups[g].size()
                << " contigs, " << profile.bases << " bases, stop model "
                << static_cast<int>(profile.code) << ", seed codons "
                << std::accumulate(profile.seed.single.begin(), profile.seed.single.end(), 0.0)
                << " votes";
            for (int k = 0; k < 3; ++k)
                std::cerr << ' ' << profile.votes.bridge[k] << '/' << profile.votes.upstream[k];
            std::cerr << " support";
            for (double value : profile.support) std::cerr << ' ' << value;
            std::cerr << " mosaics " << std::count_if(groups[g].begin(), groups[g].end(),
                [&](size_t i) { return bands[i].mixed(); }) << '\n';
        }
    }

    const Tuning tune;
    std::vector<std::vector<Gene>> calls(contigs.size());
    for (int pass = 0; pass < 2; ++pass) {
        const auto predict = [&](size_t i, unsigned lanes) {
            const auto& contig = contigs[i];
            const Profile& profile = profiles[membership[i]];
            const StrandContext context(contig.size(), calls[i]);
            const Tuning local = tune.for_group(profile.bases);
            const auto scan = [&](int lane) {
                return enumerate_genes(contig, profile.coding, profile.starts,
                                       profile.code, local, bands[i], context, lane);
            };

            std::vector<Gene> proposals;
            if (lanes > 1 && contig.size() >= 180000) {
                std::array<std::vector<Gene>, 6> frames;
                parallel(frames.size(), lanes, [&](size_t lane) { frames[lane] = scan(lane); });
                size_t count = 0;
                for (const auto& frame : frames) count += frame.size();
                proposals.reserve(count);
                for (const auto& frame : frames)
                    proposals.insert(proposals.end(), frame.begin(), frame.end());
            } else {
                proposals = scan(-1);
            }
            calls[i] = select_genes(std::move(proposals), local);
        };
        if (contigs.size() <= 4) {
            for (size_t i = 0; i < contigs.size(); ++i) predict(i, threads);
        } else {
            parallel(contigs.size(), threads, [&](size_t i) { predict(i, 1); });
        }
        if (pass == 0) parallel(groups.size(), threads, [&](size_t g) {
            Profile& profile = profiles[g];
            Counts refined, gaps;
            std::array<double, 64> termination{};
            StartCounts positive, negative;
            for (size_t i : groups[g]) {
                count_intergenic(gaps, contigs[i], calls[i]);
                for (const auto& gene : calls[i]) {
                    if (gene.length() >= 240 && gene.score >= 6.0f) {
                        const auto& contig = contigs[i];
                        count_gene(refined, contig, gene, 7);
                        if (!gene.partial_stop) {
                            const int end = gene.end(contig.size());
                            const int triplet = contig.oriented[gene.strand].triplet(end - 3);
                            if (triplet >= 0) ++termination[triplet];
                        }
                    }
                    observe_starts(positive, negative, contigs[i], gene);
                }
            }
            profile.starts.fit(positive, negative);
            refined += profile.seed;
            profile.coding = Coding(refined, profile.background, profile.code);
            profile.coding.fit_gaps(gaps, profile.background, profile.code);
            profile.coding.fit_termination(termination, profile.background, profile.code);
        });
    }

    std::ofstream out(gff);
    if (!out) throw std::runtime_error(std::string("Cannot open output: ") + gff);
    out << "##gff-version 3\n";
    size_t id = 0;
    for (size_t i = 0; i < contigs.size(); ++i) {
        for (const auto& gene : calls[i]) {
            out << contigs[i].name << "\tCodonCairn\tCDS\t" << gene.left + 1
                << '\t' << gene.right << "\t.\t" << (gene.strand ? '-' : '+')
                << "\t0\tID=cds" << ++id;
            if (gene.partial_start || gene.partial_stop) out << ";partial=true";
            out << '\n';
        }
    }
    out.close();
    if (!out) throw std::runtime_error(std::string("Cannot write output: ") + gff);
    return 0;
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: codoncairn genome.fna out.gff3 threads\n";
        return 2;
    }
    try {
        const std::string argument = argv[3];
        size_t parsed = 0;
        const int threads = std::stoi(argument, &parsed);
        if (threads < 1 || parsed != argument.size())
            throw std::runtime_error("Thread count must be a positive integer");
        return run(argv[1], argv[2], static_cast<unsigned>(threads));
    } catch (const std::exception& error) {
        std::cerr << "CodonCairn: " << error.what() << '\n';
        return 1;
    }
}
