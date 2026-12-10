// The emptyDrops Monte Carlo harness (docs/PLAN.md E4 and E5 R3; milestone M27).
//
// Runs DropletUtils 1.30.0's montecarlo_pval (src/montecarlo_pval.cpp), alpha = Inf branch, on R's own
// inputs dumped by validation/R/instrumented_emptydrops.R, with the same headers DropletUtils' conda build
// was compiled against (dqrng 0.3.2's pcg_random.hpp and convert_seed.h, BH 1.90.0-1's Boost.Random) and
// the R env's compiler and flags (build.sh). The loop below is montecarlo_pval's, statement for statement:
// only the Rcpp vectors are replaced by std::vector, and the seed vector is passed to
// dqrng::convert_seed<uint64_t>(const int*, size_t), the overload the IntegerVector one calls.
//
//   emptydrops_harness <stages dir> <out dir> [<iteration> ...]
//
// Reads from <stages dir>: r3_run_values.npy, r3_run_lengths.npy, r3_prob_sorted.npy, r1_ambient_prop.npy,
// r3_seeds.npy (iterations x 2, int32), r3_streams.npy.
// Writes to <out dir>:
//   above.npy             montecarlo_pval's result (int32, sorted order): must equal R's r3_mc_out.npy
//   alias_first.npy, alias_second.npy   the discrete_distribution's alias table (built once: the
//                         constructor is deterministic and the same in every iteration)
//   logprob.npy           std::log of the ambient proportions
//   iter_engine_calls.npy, iter_draws.npy, iter_final_curp.npy   per iteration: the pcg32 outputs used,
//                         the draws (molecules), curp after the last run (from a second, counting pass
//                         that must give the same `above`)
//   trace_<it>_engine.npy (uint32 as int64), trace_<it>_chosen.npy, trace_<it>_curp.npy (curp at each run),
//   trace_<it>_higher.npy (lower_bound's position at each run): for each listed iteration (1-based)
//   harness.json          sizes and checks
#include "convert_seed.h"
#include "pcg_random.hpp"
#include "boost/random.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// --- the alias table, read through a member pointer obtained by explicit instantiation (access checks do
// not apply to the arguments of an explicit instantiation) ---------------------------------------------------
typedef boost::random::discrete_distribution<> Sampler;
typedef boost::random::detail::real_alias_table<int, double> SamplerImpl;
struct SamplerImplTag { typedef SamplerImpl Sampler::*type; friend type get(SamplerImplTag); };
template <typename Tag, typename Tag::type M> struct Rob { friend typename Tag::type get(Tag) { return M; } };
template struct Rob<SamplerImplTag, &Sampler::_impl>;

// --- .npy ---------------------------------------------------------------------------------------------------
struct Npy {
    std::string descr;
    bool fortran = false;
    std::vector<size_t> shape;
    std::vector<char> data;
    size_t count() const { size_t n = 1; for (auto s : shape) n *= s; return n; }
};

static Npy npy_read(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    char magic[8];
    f.read(magic, 8);
    if (std::memcmp(magic, "\x93NUMPY", 6) != 0) throw std::runtime_error("not a .npy: " + path);
    uint16_t hlen = 0;
    f.read(reinterpret_cast<char*>(&hlen), 2);
    std::string h(hlen, ' ');
    f.read(&h[0], hlen);
    Npy n;
    auto d = h.find("'descr': '");
    n.descr = h.substr(d + 10, h.find('\'', d + 10) - d - 10);
    n.fortran = h.find("'fortran_order': True") != std::string::npos;
    auto s = h.find("'shape': (");
    std::string sh = h.substr(s + 10, h.find(')', s) - s - 10);
    std::stringstream ss(sh);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        tok.erase(std::remove(tok.begin(), tok.end(), ' '), tok.end());
        if (!tok.empty()) n.shape.push_back(std::stoul(tok));
    }
    size_t width = n.descr == "<f8" ? 8 : n.descr == "<i4" ? 4 : 0;
    if (!width) throw std::runtime_error("unsupported dtype " + n.descr + " in " + path);
    n.data.resize(n.count() * width);
    f.read(n.data.data(), n.data.size());
    if (!f) throw std::runtime_error("short read: " + path);
    return n;
}

template <class T> static std::vector<T> npy_vec(const Npy& n, const char* want) {
    if (n.descr != want) throw std::runtime_error(std::string("expected dtype ") + want + ", got " + n.descr);
    std::vector<T> v(n.count());
    std::memcpy(v.data(), n.data.data(), n.data.size());
    return v;
}

template <class T> static void npy_write(const std::string& path, const std::vector<T>& v, const char* descr) {
    std::string h = std::string("{'descr': '") + descr + "', 'fortran_order': False, 'shape': (" +
                    std::to_string(v.size()) + ",), }";
    size_t total = 10 + h.size() + 1;
    h += std::string((64 - total % 64) % 64, ' ') + "\n";
    std::ofstream f(path, std::ios::binary);
    f.write("\x93NUMPY\x01\x00", 8);
    uint16_t hl = static_cast<uint16_t>(h.size());
    f.write(reinterpret_cast<const char*>(&hl), 2);
    f.write(h.data(), h.size());
    f.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(T));
    if (!f) throw std::runtime_error("cannot write " + path);
}

// --- a pcg32 that counts and optionally records its outputs (the tracing pass only) ------------------------
struct CountingPcg32 {
    typedef pcg32::result_type result_type;
    pcg32 inner;
    uint64_t calls = 0;
    std::vector<int64_t>* record = nullptr;
    explicit CountingPcg32(pcg32 g) : inner(g) {}
    static constexpr result_type min() { return pcg32::min(); }
    static constexpr result_type max() { return pcg32::max(); }
    result_type operator()() {
        result_type r = inner();
        ++calls;
        if (record) record->push_back(static_cast<int64_t>(r));
        return r;
    }
};

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: emptydrops_harness <stages dir> <out dir> [<iteration> ...]\n");
        return 2;
    }
    std::string in = argv[1], out = argv[2];
    std::set<int> traced;
    for (int a = 3; a < argc; ++a) traced.insert(std::atoi(argv[a]));

    std::vector<int> totalval = npy_vec<int>(npy_read(in + "/r3_run_values.npy"), "<i4");
    std::vector<int> totallen = npy_vec<int>(npy_read(in + "/r3_run_lengths.npy"), "<i4");
    std::vector<double> prob = npy_vec<double>(npy_read(in + "/r3_prob_sorted.npy"), "<f8");
    std::vector<double> ambient = npy_vec<double>(npy_read(in + "/r1_ambient_prop.npy"), "<f8");
    Npy seeds_npy = npy_read(in + "/r3_seeds.npy");
    std::vector<int> seeds_flat = npy_vec<int>(seeds_npy, "<i4");
    std::vector<int> streams = npy_vec<int>(npy_read(in + "/r3_streams.npy"), "<i4");
    if (seeds_npy.shape.size() != 2 || seeds_npy.shape[1] != 2 || !seeds_npy.fortran)
        throw std::runtime_error("r3_seeds.npy must be an iterations x 2 Fortran-order matrix");
    const int iterations = static_cast<int>(seeds_npy.shape[0]);
    if (static_cast<int>(streams.size()) != iterations) throw std::runtime_error("streams and seeds differ in length");
    auto seed_of = [&](int it) {  // row `it` of the Fortran-order matrix: the iteration's two words, in order
        std::vector<int> s(2);
        s[0] = seeds_flat[it];
        s[1] = seeds_flat[it + iterations];
        return s;
    };

    // ===== montecarlo_pval, alpha = Inf (DropletUtils 1.30.0 src/montecarlo_pval.cpp) =====================
    if (totalval.size() != totallen.size()) {
        throw std::runtime_error("length of run value/length vectors are not the same");
    }
    const int nvalues = std::accumulate(totallen.begin(), totallen.end(), 0);
    if (nvalues != static_cast<int>(prob.size())) {
        throw std::runtime_error("sum of run lengths does not equal length of 'P' vector");
    }
    std::vector<int> above(nvalues);
    const size_t ngenes = ambient.size();
    std::vector<int> tracker(ngenes);
    std::vector<double> probs(ngenes), logprob;
    logprob.reserve(ngenes);
    for (auto a : ambient) {
        logprob.push_back(std::log(a));
    }
    std::copy(ambient.begin(), ambient.end(), probs.begin());

    for (int it = 0; it < iterations; ++it) {
        std::vector<int> s = seed_of(it);
        auto generator = pcg32(dqrng::convert_seed<uint64_t>(s.data(), s.size()), streams[it]);
        boost::random::discrete_distribution<> sampler(probs.begin(), probs.end());

        int curtotal = 0;
        std::fill(tracker.begin(), tracker.end(), 0);
        double curp = 0;

        auto abIt = above.begin();
        auto tvIt = totalval.begin();
        auto tlIt = totallen.begin();
        auto pIt = prob.begin();

        while (tvIt != totalval.end()) {
            const auto& curlen = *tlIt;
            const auto& curval = *tvIt;
            while (curtotal < curval) {
                auto chosen = sampler(generator);
                auto& curnum = tracker[chosen];
                curp += logprob[chosen];
                curp -= std::log(++curnum);
                ++curtotal;
            }
            size_t higher = std::lower_bound(pIt, pIt + curlen, curp) - pIt;
            if (higher < static_cast<size_t>(curlen)) {
                ++(*(abIt + higher));
            }
            ++tlIt;
            ++tvIt;
            pIt += curlen;
            abIt += curlen;
        }
    }
    {
        auto abIt = above.begin();
        for (const auto& curlen : totallen) {
            for (int i = 1; i < curlen; ++i) {
                const auto& prev = *abIt;
                ++abIt;
                (*abIt) += prev;
            }
            ++abIt;
        }
    }
    // ===== end of montecarlo_pval ===========================================================================
    npy_write(out + "/above.npy", above, "<i4");
    npy_write(out + "/logprob.npy", logprob, "<f8");

    Sampler table_sampler(probs.begin(), probs.end());
    const SamplerImpl& impl = table_sampler.*get(SamplerImplTag());
    std::vector<double> first;
    std::vector<int> second;
    for (const auto& e : impl._alias_table) { first.push_back(e.first); second.push_back(e.second); }
    npy_write(out + "/alias_first.npy", first, "<f8");
    npy_write(out + "/alias_second.npy", second, "<i4");

    // The tracing pass: the same loop on a counting engine, per iteration's counts, and full traces.
    std::vector<int> above2(nvalues);
    std::vector<int64_t> engine_calls(iterations), draws(iterations);
    std::vector<double> final_curp(iterations);
    for (int it = 0; it < iterations; ++it) {
        std::vector<int> s = seed_of(it);
        CountingPcg32 generator(pcg32(dqrng::convert_seed<uint64_t>(s.data(), s.size()), streams[it]));
        boost::random::discrete_distribution<> sampler(probs.begin(), probs.end());
        const bool tr = traced.count(it + 1) > 0;
        std::vector<int64_t> eng;
        std::vector<int> chosen_list, higher_list;
        std::vector<double> curp_list;
        if (tr) generator.record = &eng;
        int curtotal = 0;
        std::fill(tracker.begin(), tracker.end(), 0);
        double curp = 0;
        size_t off = 0;
        for (size_t r = 0; r < totalval.size(); ++r) {
            const int curlen = totallen[r];
            while (curtotal < totalval[r]) {
                auto chosen = sampler(generator);
                auto& curnum = tracker[chosen];
                curp += logprob[chosen];
                curp -= std::log(++curnum);
                ++curtotal;
                if (tr) chosen_list.push_back(chosen);
            }
            size_t higher = std::lower_bound(prob.begin() + off, prob.begin() + off + curlen, curp) - (prob.begin() + off);
            if (higher < static_cast<size_t>(curlen)) ++above2[off + higher];
            if (tr) { curp_list.push_back(curp); higher_list.push_back(static_cast<int>(higher)); }
            off += curlen;
        }
        engine_calls[it] = static_cast<int64_t>(generator.calls);
        draws[it] = curtotal;
        final_curp[it] = curp;
        if (tr) {
            std::string p = out + "/trace_" + std::to_string(it + 1);
            npy_write(p + "_engine.npy", eng, "<i8");
            npy_write(p + "_chosen.npy", chosen_list, "<i4");
            npy_write(p + "_curp.npy", curp_list, "<f8");
            npy_write(p + "_higher.npy", higher_list, "<i4");
        }
    }
    {
        size_t off = 0;
        for (const auto& curlen : totallen) {
            for (int i = 1; i < curlen; ++i) above2[off + i] += above2[off + i - 1];
            off += curlen;
        }
    }
    npy_write(out + "/iter_engine_calls.npy", engine_calls, "<i8");
    npy_write(out + "/iter_draws.npy", draws, "<i8");
    npy_write(out + "/iter_final_curp.npy", final_curp, "<f8");
    const bool same = above == above2;
    std::ofstream j(out + "/harness.json");
    j << "{\n  \"iterations\": " << iterations << ",\n  \"runs\": " << totalval.size() << ",\n  \"tested\": " << nvalues
      << ",\n  \"genes\": " << ngenes << ",\n  \"tracing_pass_same_above\": " << (same ? "true" : "false")
      << ",\n  \"engine_calls_total\": " << std::accumulate(engine_calls.begin(), engine_calls.end(), int64_t(0))
      << ",\n  \"draws_total\": " << std::accumulate(draws.begin(), draws.end(), int64_t(0)) << "\n}\n";
    std::printf("harness: %d iterations, %zu runs, %d tested, %zu genes; tracing pass %s\n", iterations,
                totalval.size(), nvalues, ngenes, same ? "same" : "DIFFERENT");
    return same ? 0 : 1;
}
