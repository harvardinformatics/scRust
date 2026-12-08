// libstdc++'s std::sort on xgboost's column entries (docs/PLAN.md D3; milestone M22, Q6): the order it
// leaves equal values in, which decides the order of ColMaker's sums. Each case sorts n entries
// {index = position, fvalue} with xgboost's Entry::CmpValue (fvalue only), by std::sort and by
// std::partial_sort(first, last, last) (std::sort's heapsort fallback), and writes the indices in their
// sorted order: in full for n <= 64, else their FNV-1a hash (64-bit, over the little-endian uint32s).
// The values come from std::mt19937 (seed per case), so the Rust test makes the same inputs.
//
//   q6_std_sort <out dir>  ->  <out dir>/cxx_sort.tsv
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

struct Entry {  // xgboost/data.h
  std::uint32_t index;
  float fvalue;
  static bool CmpValue(const Entry &a, const Entry &b) { return a.fvalue < b.fvalue; }
};

// The kinds of input (also in crates/rcompat/tests/q6_sort.rs).
static float value(int kind, std::uint32_t i, std::uint32_t n, std::mt19937 &g) {
  switch (kind) {
    case 0: return static_cast<float>(g() % 2);                         // two values
    case 1: return static_cast<float>(g() % 4);                         // four values
    case 2: return static_cast<float>(g() % 50);                        // fifty values
    case 3: return static_cast<float>(g() >> 8) / 16777216.0f;          // distinct, mostly
    case 4: return static_cast<float>(i / 7);                           // sorted, runs of ties
    case 5: return static_cast<float>((n - i) / 3);                     // reversed, runs of ties
    case 6: return 1.0f;                                                // all equal
    case 7: {                                                           // organ pipe
      std::uint32_t h = n / 2;
      return static_cast<float>(i < h ? i : n - i);
    }
    case 8: {  // the median-of-3 killer (Musser 1997), forcing introsort's heapsort
      std::uint32_t k = n / 2;
      if (i < k) return static_cast<float>(i % 2 == 0 ? i + 1 : k + i);
      return static_cast<float>(2 * (i - k + 1));
    }
    default: return 0.0f;
  }
}

int main(int argc, char **argv) {
  if (argc < 2) return 2;
  std::string path = std::string(argv[1]) + "/cxx_sort.tsv";
  FILE *f = std::fopen(path.c_str(), "w");
  if (!f) return 1;
  std::fprintf(f, "# libstdc++ std::sort with xgboost's Entry::CmpValue; validation/cxx/q6_std_sort.cc\n");
  std::fprintf(f, "case\talgo\tkind\tn\tseed\tfnv1a\torder\n");
  const std::uint32_t sizes[] = {0, 1, 2, 3, 5, 16, 17, 31, 33, 64, 100, 257, 1000, 1763, 2048, 5000};
  int id = 0;
  // algo 0: std::sort; algo 1: std::partial_sort(first, last, last), the heapsort std::sort falls back on
  for (int algo = 0; algo <= 1; ++algo)
  for (int kind = 0; kind <= 8; ++kind) {
    for (std::uint32_t n : sizes) {
      std::uint32_t seed = 1000u * kind + n;
      std::mt19937 g(seed);
      std::vector<Entry> v(n);
      for (std::uint32_t i = 0; i < n; ++i) v[i] = Entry{i, value(kind, i, n, g)};
      if (algo == 0)
        std::sort(v.begin(), v.end(), Entry::CmpValue);
      else
        std::partial_sort(v.begin(), v.end(), v.end(), Entry::CmpValue);
      std::uint64_t h = 1469598103934665603ull;
      for (auto &e : v)
        for (int b = 0; b < 4; ++b) {
          h ^= (e.index >> (8 * b)) & 0xffu;
          h *= 1099511628211ull;
        }
      std::fprintf(f, "%d\t%d\t%d\t%u\t%u\t%016llx\t", id++, algo, kind, n, seed, static_cast<unsigned long long>(h));
      if (n <= 64)
        for (std::uint32_t i = 0; i < n; ++i) std::fprintf(f, i ? ",%u" : "%u", v[i].index);
      std::fprintf(f, "\n");
    }
  }
  std::fclose(f);
  return 0;
}
