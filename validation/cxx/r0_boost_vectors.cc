// R0 reference vectors for emptyDrops' C++ primitives (docs/PLAN.md E5; milestone M28), from the headers
// DropletUtils 1.30.0 was compiled against: dqrng 0.3.2's convert_seed.h and pcg_random.hpp (pcg32), and
// BH 1.90.0-1's Boost.Random (uniform_int_distribution<int>, uniform_01<double>, discrete_distribution<>),
// used exactly as montecarlo_pval uses them. Build and run with validation/cxx/r0_boost_vectors.sh.
//
//   r0_boost_vectors <out dir>
//
// Writes r0_convert_seed.tsv, r0_pcg32.tsv, r0_uniform_int.tsv, r0_uniform_01.tsv and r0_alias.tsv. Doubles
// as IEEE-754 bit patterns (16 hex digits); lists comma-separated, "-" when empty; lines starting with "#"
// describe the columns. Engine calls are counted by a wrapper that only forwards to pcg32.
#include "convert_seed.h"
#include "pcg_random.hpp"
#include "boost/random.hpp"

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <random>
#include <string>
#include <vector>

// the alias table, read through a member pointer obtained by explicit instantiation (as the M27 harness)
typedef boost::random::discrete_distribution<> Sampler;
typedef boost::random::detail::real_alias_table<int, double> SamplerImpl;
struct SamplerImplTag { typedef SamplerImpl Sampler::*type; friend type get(SamplerImplTag); };
template <typename Tag, typename Tag::type M> struct Rob { friend typename Tag::type get(Tag) { return M; } };
template struct Rob<SamplerImplTag, &Sampler::_impl>;

static std::string hex(double x) {
    std::uint64_t b;
    std::memcpy(&b, &x, 8);
    char s[17];
    std::snprintf(s, sizeof s, "%016" PRIx64, b);
    return s;
}

template <class T, class F> static std::string join(const std::vector<T>& v, F f) {
    if (v.empty()) return "-";
    std::string s;
    for (size_t i = 0; i < v.size(); ++i) { if (i) s += ','; s += f(v[i]); }
    return s;
}
static std::string ints(const std::vector<int>& v) { return join(v, [](int x) { return std::to_string(x); }); }
static std::string u32s(const std::vector<uint32_t>& v) { return join(v, [](uint32_t x) { return std::to_string(x); }); }
static std::string hexs(const std::vector<double>& v) { return join(v, hex); }

struct Counting {
    typedef pcg32::result_type result_type;
    pcg32 inner;
    uint64_t calls = 0;
    explicit Counting(pcg32 g) : inner(g) {}
    static constexpr result_type min() { return pcg32::min(); }
    static constexpr result_type max() { return pcg32::max(); }
    result_type operator()() { ++calls; return inner(); }
};

struct Eng { std::vector<int> words; int stream; };
static pcg32 make(const Eng& e) { return pcg32(dqrng::convert_seed<uint64_t>(e.words.data(), e.words.size()), e.stream); }
static std::string eng_cols(const Eng& e) { return ints(e.words) + "\t" + std::to_string(e.stream); }

static const std::vector<Eng> ENGINES = {
    {{0, 0}, 0}, {{0, 1}, 1}, {{12345, 678}, 1}, {{-1, -1}, 10000}, {{INT_MIN, INT_MAX}, 7},
    {{1234567, -98765}, -1}, {{42}, 54}, {{0, 42}, 54}, {{-2147483647, 5}, 2147483647}, {{}, 3},
};

int main(int argc, char** argv) {
    if (argc != 2) { std::fprintf(stderr, "usage: r0_boost_vectors <out dir>\n"); return 2; }
    std::string out = argv[1];

    {   // convert_seed<uint64_t>(const int*, size_t)
        std::ofstream f(out + "/r0_convert_seed.tsv");
        f << "# words\tconvert_seed<uint64_t> (or error)\n";
        std::vector<std::vector<int>> cases = {{}, {0}, {1}, {-1}, {INT_MIN}, {1, 2}, {-1, -1}, {INT_MAX, INT_MIN},
                                               {0, 0, 5}, {0, -1, -1}, {1, 0, 0}, {-1, 0, 0, 0}, {0, 0, 0, 1}};
        for (auto& w : cases) {
            f << ints(w) << '\t';
            try { f << dqrng::convert_seed<uint64_t>(w.data(), w.size()); }
            catch (std::exception&) { f << "error"; }
            f << '\n';
        }
    }
    {   // pcg32 outputs
        std::ofstream f(out + "/r0_pcg32.tsv");
        f << "# words\tstream\tthe first 1000 outputs\n";
        for (auto& e : ENGINES) {
            pcg32 g = make(e);
            std::vector<uint32_t> v;
            for (int i = 0; i < 1000; ++i) v.push_back(g());
            f << eng_cols(e) << '\t' << u32s(v) << '\n';
        }
    }
    {   // uniform_int_distribution<int>(lo, hi)(eng): 1000 draws and the engine calls they took
        std::ofstream f(out + "/r0_uniform_int.tsv");
        f << "# words\tstream\tmin\tmax\t1000 draws\tengine calls\n";
        // the gene counts of tiers T and P (n - 1), and the branches' edges
        std::vector<std::pair<int, int>> ranges = {
            {0, 0}, {7, 7}, {0, 1}, {0, 2}, {0, 3}, {0, 1103}, {0, 20702}, {0, 31973}, {0, 25155}, {0, 22799},
            {0, 12016}, {0, 63535}, {-5, 5}, {0, 1073741824}, {0, 2147483646}, {0, INT_MAX}, {-1, INT_MAX},
            {INT_MIN, -1}, {INT_MIN, INT_MAX}, {INT_MIN, 0}, {-1000000, 2000000000}};
        for (size_t k = 0; k < ranges.size(); ++k) {
            const Eng& e = ENGINES[k % ENGINES.size()];
            Counting g(make(e));
            std::vector<int> v;
            for (int i = 0; i < 1000; ++i) v.push_back(boost::random::uniform_int_distribution<int>(ranges[k].first, ranges[k].second)(g));
            f << eng_cols(e) << '\t' << ranges[k].first << '\t' << ranges[k].second << '\t' << ints(v) << '\t' << g.calls << '\n';
        }
    }
    {   // uniform_01<double>()(eng)
        std::ofstream f(out + "/r0_uniform_01.tsv");
        f << "# words\tstream\t1000 draws\tengine calls\n";
        for (auto& e : ENGINES) {
            Counting g(make(e));
            std::vector<double> v;
            for (int i = 0; i < 1000; ++i) v.push_back(boost::random::uniform_01<double>()(g));
            f << eng_cols(e) << '\t' << hexs(v) << '\t' << g.calls << '\n';
        }
    }
    {   // discrete_distribution<>(first, last): the alias table, and 2000 draws
        std::ofstream f(out + "/r0_alias.tsv");
        f << "# case\tweights\ttable: probabilities\ttable: aliases\twords\tstream\t2000 draws\tengine calls\n";
        std::mt19937 mt(20261210);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        auto unif = [&](int n) { std::vector<double> w(n); for (auto& x : w) x = U(mt); return w; };
        std::vector<std::pair<std::string, std::vector<double>>> cases = {
            {"empty", {}}, {"one", {3.0}}, {"two_equal", {0.5, 0.5}}, {"ramp", {1, 2, 3, 4}}, {"two", {3, 1}},
            {"sevenths", std::vector<double>(7, 1.0 / 7)}, {"tiny", {1e-300, 1}}, {"zeros", {0, 1, 0, 2}},
            {"all_zero", {0, 0, 0}}, {"overflow", {1e308, 1e308, 1e307}}, {"unif10", unif(10)},
            {"unif1000", unif(1000)}, {"descending", {}}, {"good_turing_like", {}}, {"one_large", {}}};
        for (auto& c : cases) {
            if (c.first == "descending") { c.second = unif(200); std::sort(c.second.rbegin(), c.second.rend()); }
            if (c.first == "good_turing_like") {
                // many genes with the shared zero-count proportion, the rest from a long tail, normalised
                std::vector<double> w(900, 2.5e-6);
                for (int i = 0; i < 300; ++i) w.push_back(std::pow(U(mt), 4) * 0.01);
                double s = 0; for (double x : w) s += x;
                for (double& x : w) x /= s;
                c.second = w;
            }
            if (c.first == "one_large") { c.second = unif(50); c.second[17] = 1000.0; }
        }
        for (size_t k = 0; k < cases.size(); ++k) {
            const auto& w = cases[k].second;
            Sampler sampler(w.begin(), w.end());
            const SamplerImpl& impl = sampler.*get(SamplerImplTag());
            std::vector<double> first;
            std::vector<int> second;
            for (const auto& e : impl._alias_table) { first.push_back(e.first); second.push_back(e.second); }
            const Eng& e = ENGINES[k % ENGINES.size()];
            Counting g(make(e));
            std::vector<int> draws;
            for (int i = 0; i < 2000; ++i) draws.push_back(sampler(g));
            f << cases[k].first << '\t' << hexs(w) << '\t' << hexs(first) << '\t' << ints(second) << '\t'
              << eng_cols(e) << '\t' << ints(draws) << '\t' << g.calls << '\n';
        }
    }
    std::printf("r0_boost_vectors: written to %s\n", out.c_str());
    return 0;
}
