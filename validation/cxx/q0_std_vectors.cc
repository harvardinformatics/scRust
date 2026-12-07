// Q0 reference vectors for the C++ standard library as xgboost 3.2.0.1 uses it (docs/PLAN.md D2, D5;
// milestone M19): std::mt19937, std::generate_canonical<double, 53>, std::bernoulli_distribution, and
// std::ostream's fixed output with precision max_digits10 (Learner::EvalOneIter). Build and run with
// validation/cxx/q0_std_vectors.sh (the R env's g++, with _GLIBCXX_USE_OLD_GENERATE_CANONICAL: the
// pre-P0952 generate_canonical of GCC 14.3, which compiled the installed xgboost).
//
//   q0_std_vectors <out dir> [new]
// With "new" (a build without the macro: GCC 16's P0952 generate_canonical) it writes only
// cxx_canonical_new.tsv, for the count of decisions the two definitions would make differently.
//
// Doubles as IEEE-754 bit patterns (16 hex digits); lines starting with "#" describe the columns.

#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static std::string hex(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, 8);
  char s[17];
  std::snprintf(s, sizeof s, "%016" PRIx64, b);
  return s;
}

static double unhex(std::uint64_t b) {
  double x;
  std::memcpy(&x, &b, 8);
  return x;
}

static void canonical(const std::string& path) {
  // generate_canonical<double, 53> from several seeds: 5,000 values each, then the next raw output.
  std::ofstream f(path);
  f << "# seed\tgenerate_canonical<double, 53>(mt19937(seed)), 5000 values\tnext raw output\n";
  for (std::uint32_t seed : {0u, 1u, 5489u, 12345u, 4294967295u}) {
    std::mt19937 g(seed);
    f << seed << '\t';
    for (int i = 0; i < 5000; ++i) {
      double u = std::generate_canonical<double, std::numeric_limits<double>::digits>(g);
      f << (i ? "," : "") << hex(u);
    }
    f << '\t' << g() << '\n';
  }
}

int main(int argc, char** argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: q0_std_vectors <out dir> [new]\n");
    return 2;
  }
  std::string out = argv[1];
  if (argc > 2 && std::string(argv[2]) == "new") {
    canonical(out + "/cxx_canonical_new.tsv");
    return 0;
  }
#ifndef _GLIBCXX_USE_OLD_GENERATE_CANONICAL
  std::fprintf(stderr, "build with -D_GLIBCXX_USE_OLD_GENERATE_CANONICAL for the reference vectors\n");
  return 2;
#endif

  // mt19937: raw outputs, including past the first regeneration (624) and after discard().
  {
    std::ofstream f(out + "/cxx_mt19937.tsv");
    f << "# seed\tfirst 2000 outputs of mt19937(seed)\toutput after discard(1000000) more\n";
    for (std::uint32_t seed : {0u, 1u, 5489u, 12345u, 4294967295u}) {
      std::mt19937 g(seed);
      f << seed << '\t';
      for (int i = 0; i < 2000; ++i) f << (i ? "," : "") << g();
      g.discard(1000000);
      f << '\t' << g() << '\n';
    }
    std::mt19937 d;  // default-constructed
    f << "default\t";
    for (int i = 0; i < 2000; ++i) f << (i ? "," : "") << d();
    d.discard(1000000);
    f << '\t' << d() << '\n';
  }

  canonical(out + "/cxx_canonical.tsv");

  // bernoulli_distribution(p) on mt19937(seed): 20,000 draws as 0/1, then the next raw output.
  {
    std::ofstream f(out + "/cxx_bernoulli.tsv");
    f << "# seed\tp\t20000 draws of bernoulli_distribution(p) (0/1)\tnext raw output\n";
    for (std::uint32_t seed : {0u, 1u, 12345u}) {
      for (double p : {0.75, 0.5, 0.0, 1.0, 1e-9, 0.999999999}) {
        std::mt19937 g(seed);
        std::bernoulli_distribution coin_flip(p);
        f << seed << '\t' << hex(p) << '\t';
        for (int i = 0; i < 20000; ++i) f << (coin_flip(g) ? '1' : '0');
        f << '\t' << g() << '\n';
      }
    }
  }

  // ostream fixed, precision max_digits10 (17), as EvalOneIter writes; also precision 0..20 on a few.
  {
    std::ofstream f(out + "/cxx_fixed17.tsv");
    f << "# x\tos << fixed << x, precision 17\n";
    std::vector<double> xs = {0.0, -0.0, 1.0, 0.5, 0.25, 0.1, 0.2, 0.3, 1e-17, 5e-18, 4.9999999999999996e-18,
                              1.5e-17, 2.5e-17, 1e-300, 4.9406564584124654e-324, 0.69314718055994529,
                              0.99999999999999989, 123456.789, 1e20, 1.7976931348623157e308,
                              -0.6931471805599453, std::numeric_limits<double>::infinity(),
                              -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()};
    // exact ties at the 17th decimal: k * 2^-n with an 18th decimal digit of 5
    for (int n = 54; n <= 60; ++n)
      for (int k = 1; k < 40; k += 3) xs.push_back(std::ldexp(static_cast<double>(k), -n));
    std::mt19937_64 r(19);
    for (int i = 0; i < 6000; ++i) {
      std::uint64_t b = r();
      switch (i % 4) {
        case 0: xs.push_back(unhex((b >> 12) | 0x3fe0000000000000ULL) - 0.5); break;  // (0, 0.5): log-losses
        case 1: xs.push_back(unhex((b >> 12) | 0x3ff0000000000000ULL) - 1.0); break;  // [0, 1)
        case 2: xs.push_back(unhex(b & 0x7fefffffffffffffULL)); break;                 // any finite positive
        default: xs.push_back(std::ldexp(static_cast<double>(b >> 11), -53 - static_cast<int>(b % 20)));
      }
    }
    for (double x : xs) {
      std::ostringstream os;
      os.precision(std::numeric_limits<double>::max_digits10);
      os << std::setiosflags(std::ios::fixed) << x;
      f << hex(x) << '\t' << os.str() << '\n';
    }
    std::ofstream g(out + "/cxx_fixed_prec.tsv");
    g << "# x\tprecision\tos << fixed << x\n";
    for (double x : {0.5, 1.5, 2.5, 0.125, 0.375, 1e-5, 0.1, 2.0 / 3.0, 1e16 + 2})
      for (int p = 0; p <= 20; ++p) {
        std::ostringstream os;
        os.precision(p);
        os << std::setiosflags(std::ios::fixed) << x;
        g << hex(x) << '\t' << p << '\t' << os.str() << '\n';
      }
  }
  return 0;
}
