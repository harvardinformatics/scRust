// xgboost harness (docs/PLAN.md D3, D4; milestone M18): replays one of scDblFinder's training
// calls (scDblFinder:::.xgbtrain: xgb.cv, then xgboost() and predict()) on R's own feature matrix,
// through the C API of xgboost 3.2.0.1 built from the R package's sources with the R env's
// compiler and flags (build.sh), and dumps every tree, the gradients and the predictions.
//
// It makes the same C calls, with the same arguments and in the same order, as the R package's
// glue (src/xgboost_R.cc) makes for R's call:
//   xgb.cv: XGDMatrixCreateFromDense on as.matrix(d2) (column-major, missing NaN), the label
//     (f8) and the column names as feature names, per fold k XGDMatrixSliceDMatrixEx(dtest = folds[k], dtrain = the other folds in
//     order), XGBoosterCreate([dtrain, dtest]) and XGBoosterSetParam for each parameter R set (in
//     R's order, from the instrumented run's boosters.tsv); then per round, per fold:
//     XGBoosterUpdateOneIter and XGBoosterEvalOneIter([dtrain, dtest], ["train", "test"]); the
//     number of rounds R ran is given (--niter): R's early stopping is checked by compare.R;
//   xgboost(): a new DMatrix of the same matrix, label and names, XGBoosterCreate([dm]),
//     XGBoosterSetParam as R, the feature names copied to the booster (xgb.train's
//     XGBoosterCopyInfoFromDMatrix_R), --nrounds rounds of XGBoosterUpdateOneIter;
//   predict(fit, as.matrix(preds)): XGBoosterPredictFromDense on every row (missing NaN).
//
// Usage:
//   xgb_harness --preds q6_preds.npy --columns q6_preds_columns.txt --excluded q6_trainK_excluded.npy --labels q6_trainK_labels.npy
//     --folds q6_trainK_folds.npy --fold-sizes q6_trainK_fold_sizes.npy
//     --boosters q6_trainK_boosters.tsv --niter N --nrounds M --out DIR
// Output in DIR:
//   cv<j>_dump.txt, cv<j>_model.json, cv<j>_config.json   each CV booster after the last round
//     (the dump as R's xgb.dump(with_stats = TRUE) returns it, one line per element)
//   cv_eval.tsv            iteration (1-based), fold, the C++ evaluation string (which holds tabs)
//   final_dump.txt, final_model.json, final_config.json
//   predictions.npy        predict() on every row of preds, float widened to f8 (as R does)
//   gradients.bin          for every XGBoosterUpdateOneIter: int32 booster, int32 iter, int64 n,
//                          then n (grad, hess) float32 pairs and n float32 margins (the raw
//                          predictions the gradient was computed from), little-endian
//   harness.json           what ran

#include <xgboost/c_api.h>

#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// The gradient observer (build.sh inserts the call into Learner::UpdateOneIter).
extern "C" void (*xgboost_harness_gradient_hook)(int, const void *, std::size_t, const float *,
                                                  std::size_t);

namespace {

#define XGB(call)                                                                       \
  do {                                                                                  \
    if ((call) != 0) {                                                                  \
      throw std::runtime_error(std::string(#call) + ": " + XGBGetLastError());          \
    }                                                                                   \
  } while (0)

struct Npy {
  std::string descr;
  bool fortran = false;
  std::vector<std::size_t> shape;
  std::vector<char> data;
};

Npy read_npy(const std::string &path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot open " + path);
  char magic[8];
  f.read(magic, 8);
  if (std::memcmp(magic, "\x93NUMPY", 6) != 0) throw std::runtime_error("not npy: " + path);
  std::uint16_t hlen = 0;
  f.read(reinterpret_cast<char *>(&hlen), 2);
  std::string header(hlen, '\0');
  f.read(header.data(), hlen);
  Npy n;
  auto d = header.find("'descr': '");
  n.descr = header.substr(d + 10, header.find('\'', d + 10) - d - 10);
  n.fortran = header.find("'fortran_order': True") != std::string::npos;
  auto s = header.find("'shape': (");
  auto e = header.find(')', s);
  std::stringstream ss(header.substr(s + 10, e - s - 10));
  std::string tok;
  while (std::getline(ss, tok, ',')) {
    if (tok.find_first_not_of(' ') == std::string::npos) continue;
    n.shape.push_back(std::stoull(tok));
  }
  std::size_t count = 1;
  for (auto v : n.shape) count *= v;
  std::size_t size = n.descr == "<f8" ? 8 : 4;
  n.data.resize(count * size);
  f.read(n.data.data(), static_cast<std::streamsize>(n.data.size()));
  if (!f) throw std::runtime_error("short read: " + path);
  return n;
}

std::vector<int> as_ints(const Npy &n) {
  if (n.descr != "<i4") throw std::runtime_error("expected <i4, got " + n.descr);
  std::vector<int> v(n.data.size() / 4);
  std::memcpy(v.data(), n.data.data(), n.data.size());
  return v;
}

void write_npy_f8(const std::string &path, const std::vector<double> &v) {
  std::string header = "{'descr': '<f8', 'fortran_order': False, 'shape': (" +
                       std::to_string(v.size()) + ",), }";
  std::size_t total = 10 + header.size() + 1;
  header += std::string((64 - total % 64) % 64, ' ') + "\n";
  std::ofstream f(path, std::ios::binary);
  f.write("\x93NUMPY\x01\x00", 8);
  std::uint16_t hlen = static_cast<std::uint16_t>(header.size());
  f.write(reinterpret_cast<const char *>(&hlen), 2);
  f.write(header.data(), static_cast<std::streamsize>(header.size()));
  f.write(reinterpret_cast<const char *>(v.data()), static_cast<std::streamsize>(v.size() * 8));
}

// The array interface xgboost's linalg::ArrayInterfaceStr writes for R's column-major double
// matrix (MakeArrayInterfaceFromRMat): shape (rows, cols), byte strides (8, 8 * rows).
std::string array_interface_f(const double *ptr, std::size_t rows, std::size_t cols) {
  std::ostringstream s;
  s << "{\"data\":[" << reinterpret_cast<std::uintptr_t>(ptr) << ",true],\"shape\":[" << rows
    << "," << cols << "],\"strides\":[8," << 8 * rows
    << "],\"typestr\":\"<f8\",\"version\":3}";
  return s.str();
}

std::string array_interface_vec(const double *ptr, std::size_t n) {
  std::ostringstream s;
  s << "{\"data\":[" << reinterpret_cast<std::uintptr_t>(ptr) << ",true],\"shape\":[" << n
    << "],\"strides\":[8],\"typestr\":\"<f8\",\"version\":3}";
  return s.str();
}

struct Param {
  int booster;
  bool in_cv;
  int cache;
  std::string name, value;
};

std::vector<Param> read_boosters(const std::string &path) {
  std::ifstream f(path);
  if (!f) throw std::runtime_error("cannot open " + path);
  std::string line;
  std::getline(f, line);  // header: booster in_cv cache order name value
  std::vector<Param> out;
  while (std::getline(f, line)) {
    std::vector<std::string> c;
    std::stringstream ss(line);
    std::string tok;
    while (std::getline(ss, tok, '\t')) c.push_back(tok);
    if (c.size() != 6) throw std::runtime_error("bad boosters.tsv line: " + line);
    out.push_back({std::stoi(c[0]), c[1] == "TRUE", std::stoi(c[2]), c[4], c[5]});
  }
  return out;
}

// Gradient observer state.
std::FILE *g_grad = nullptr;
int g_booster = 0;
extern "C" void observe(int iter, const void *gpair, std::size_t n, const float *margin,
                        std::size_t nm) {
  if (!g_grad) return;
  std::int32_t b = g_booster, it = iter;
  std::int64_t nn = static_cast<std::int64_t>(n);
  std::fwrite(&b, 4, 1, g_grad);
  std::fwrite(&it, 4, 1, g_grad);
  std::fwrite(&nn, 8, 1, g_grad);
  std::fwrite(gpair, 8, n, g_grad);
  if (nm != n) throw std::runtime_error("margins and gradients differ in length");
  std::fwrite(margin, 4, nm, g_grad);
}

// xgb.DMatrix(data = <matrix with column names>, label = ...): the matrix, the label, and the
// column names as feature names (XGDMatrixSetStrFeatureInfo).
DMatrixHandle make_dmatrix(const std::vector<double> &x_f, std::size_t rows, std::size_t cols,
                           const std::vector<double> &label, const std::vector<std::string> &names) {
  DMatrixHandle h;
  auto arr = array_interface_f(x_f.data(), rows, cols);
  XGB(XGDMatrixCreateFromDense(arr.c_str(), "{\"missing\":NaN,\"nthread\":-1}", &h));
  auto lab = array_interface_vec(label.data(), label.size());
  XGB(XGDMatrixSetInfoFromInterface(h, "label", lab.c_str()));
  std::vector<const char *> c;
  for (const auto &n : names) c.push_back(n.c_str());
  XGB(XGDMatrixSetStrFeatureInfo(h, "feature_name", c.data(), c.size()));
  return h;
}

// xgb.train's XGBoosterCopyInfoFromDMatrix_R: the DMatrix's feature names (and types) to the booster.
void copy_info(BoosterHandle b, DMatrixHandle d) {
  for (const char *field : {"feature_name", "feature_type"}) {
    const char **v = nullptr;
    bst_ulong len = 0;
    XGB(XGDMatrixGetStrFeatureInfo(d, field, &len, &v));
    if (len) XGB(XGBoosterSetStrFeatureInfo(b, field, v, len));
  }
}

void set_params(BoosterHandle b, const std::vector<Param> &ps, int booster) {
  for (const auto &p : ps) {
    if (p.booster == booster) XGB(XGBoosterSetParam(b, p.name.c_str(), p.value.c_str()));
  }
}

// R's xgb.dump(with_stats = TRUE): "booster[i]\n" + each tree's text, tabs removed, split into
// lines, blank lines dropped.
void write_dump(BoosterHandle b, const std::string &path) {
  bst_ulong len = 0;
  const char **arr = nullptr;
  XGB(XGBoosterDumpModelEx(b, "", 1, "text", &len, &arr));
  std::ofstream f(path);
  for (bst_ulong i = 0; i < len; ++i) {
    std::string s = "booster[" + std::to_string(i) + "]\n" + arr[i];
    std::string t;
    for (char c : s) if (c != '\t') t += c;
    std::stringstream ss(t);
    std::string line;
    while (std::getline(ss, line, '\n')) {
      if (line.find_first_not_of(" \t\r\f\v") == std::string::npos) continue;
      f << line << "\n";
    }
  }
}

void write_model(BoosterHandle b, const std::string &prefix) {
  bst_ulong len = 0;
  const char *buf = nullptr;
  XGB(XGBoosterSaveModelToBuffer(b, "{\"format\":\"json\"}", &len, &buf));
  std::ofstream(prefix + "_model.json", std::ios::binary).write(buf, static_cast<std::streamsize>(len));
  XGB(XGBoosterSaveJsonConfig(b, &len, &buf));
  std::ofstream(prefix + "_config.json", std::ios::binary).write(buf, static_cast<std::streamsize>(len));
  write_dump(b, prefix + "_dump.txt");
}

}  // namespace

int main(int argc, char **argv) {
  try {
    std::map<std::string, std::string> a;
    for (int i = 1; i + 1 < argc; i += 2) a[std::string(argv[i]).substr(2)] = argv[i + 1];
    for (const char *k : {"preds", "columns", "excluded", "labels", "folds", "fold-sizes", "boosters", "niter",
                          "nrounds", "out"}) {
      if (!a.count(k)) throw std::runtime_error(std::string("missing --") + k);
    }
    const std::string out = a["out"];
    const int niter = std::stoi(a["niter"]), nrounds = std::stoi(a["nrounds"]);

    Npy P = read_npy(a["preds"]);
    if (P.descr != "<f8" || !P.fortran || P.shape.size() != 2) throw std::runtime_error("preds: f8 Fortran matrix expected");
    const std::size_t n = P.shape[0], m = P.shape[1];
    const double *pv = reinterpret_cast<const double *>(P.data.data());
    auto excluded = as_ints(read_npy(a["excluded"]));
    auto labels = as_ints(read_npy(a["labels"]));
    auto folds = as_ints(read_npy(a["folds"]));
    auto fold_sizes = as_ints(read_npy(a["fold-sizes"]));
    auto params = read_boosters(a["boosters"]);
    std::vector<std::string> names;
    {
      std::ifstream f(a["columns"]);
      if (!f) throw std::runtime_error("cannot open " + a["columns"]);
      std::string line;
      while (std::getline(f, line)) names.push_back(line);
      if (names.size() != m) throw std::runtime_error("columns: expected one name per column");
    }

    // The training rows: preds[-w, ], the rows not excluded, in increasing order.
    std::vector<char> drop(n, 0);
    for (int w : excluded) drop.at(static_cast<std::size_t>(w)) = 1;
    std::vector<std::size_t> rows;
    for (std::size_t i = 0; i < n; ++i) if (!drop[i]) rows.push_back(i);
    const std::size_t nt = rows.size();
    if (labels.size() != nt) throw std::runtime_error("labels and training rows differ in number");
    std::vector<double> X(nt * m);
    for (std::size_t j = 0; j < m; ++j)
      for (std::size_t r = 0; r < nt; ++r) X[j * nt + r] = pv[j * n + rows[r]];
    std::vector<double> y(labels.begin(), labels.end());

    g_grad = std::fopen((out + "/gradients.bin").c_str(), "wb");
    if (!g_grad) throw std::runtime_error("cannot write gradients.bin");
    xgboost_harness_gradient_hook = observe;

    // xgb.cv
    const int nfold = static_cast<int>(fold_sizes.size());
    std::vector<std::vector<int>> fold(nfold);
    {
      std::size_t off = 0;
      for (int k = 0; k < nfold; ++k) {
        fold[k].assign(folds.begin() + off, folds.begin() + off + fold_sizes[k]);
        off += fold_sizes[k];
      }
    }
    DMatrixHandle dall = make_dmatrix(X, nt, m, y, names);
    std::vector<DMatrixHandle> dtrain(nfold), dtest(nfold);
    std::vector<BoosterHandle> bst(nfold);
    for (int k = 0; k < nfold; ++k) {
      XGB(XGDMatrixSliceDMatrixEx(dall, fold[k].data(), fold[k].size(), &dtest[k], 1));
      std::vector<int> tr;
      for (int j = 0; j < nfold; ++j) if (j != k) tr.insert(tr.end(), fold[j].begin(), fold[j].end());
      XGB(XGDMatrixSliceDMatrixEx(dall, tr.data(), tr.size(), &dtrain[k], 1));
      DMatrixHandle cache[2] = {dtrain[k], dtest[k]};
      XGB(XGBoosterCreate(cache, 2, &bst[k]));
      set_params(bst[k], params, k + 1);
    }
    std::ofstream ev(out + "/cv_eval.tsv");
    ev << "iteration\tfold\teval\n";
    for (int it = 0; it < niter; ++it) {
      for (int k = 0; k < nfold; ++k) {
        g_booster = k + 1;
        XGB(XGBoosterUpdateOneIter(bst[k], it, dtrain[k]));
        DMatrixHandle evm[2] = {dtrain[k], dtest[k]};
        const char *names[2] = {"train", "test"};
        const char *res = nullptr;
        XGB(XGBoosterEvalOneIter(bst[k], it, evm, names, 2, &res));
        ev << it + 1 << "\t" << k + 1 << "\t" << res << "\n";
      }
    }
    ev.close();
    for (int k = 0; k < nfold; ++k) {
      write_model(bst[k], out + "/cv" + std::to_string(k + 1));
      XGBoosterFree(bst[k]);
      XGDMatrixFree(dtrain[k]);
      XGDMatrixFree(dtest[k]);
    }
    XGDMatrixFree(dall);

    // xgboost(): the final fit
    DMatrixHandle dm = make_dmatrix(X, nt, m, y, names);
    BoosterHandle fit;
    XGB(XGBoosterCreate(&dm, 1, &fit));
    set_params(fit, params, nfold + 1);
    copy_info(fit, dm);
    g_booster = nfold + 1;
    for (int it = 0; it < nrounds; ++it) XGB(XGBoosterUpdateOneIter(fit, it, dm));
    write_model(fit, out + "/final");

    // predict(fit, as.matrix(preds))
    auto arr = array_interface_f(pv, n, m);
    const char *cfg =
        "{\"training\":false,\"strict_shape\":false,\"iteration_begin\":0,\"iteration_end\":0,"
        "\"type\":0,\"missing\":NaN}";
    const bst_ulong *shape = nullptr;
    bst_ulong dim = 0;
    const float *res = nullptr;
    XGB(XGBoosterPredictFromDense(fit, arr.c_str(), cfg, nullptr, &shape, &dim, &res));
    std::vector<double> pred(res, res + n);
    write_npy_f8(out + "/predictions.npy", pred);
    std::fclose(g_grad);
    g_grad = nullptr;

    std::ofstream h(out + "/harness.json");
    int major, minor, patch;
    XGBoostVersion(&major, &minor, &patch);
    h << "{\"rows\":" << n << ",\"cols\":" << m << ",\"training_rows\":" << nt << ",\"nfold\":" << nfold
      << ",\"niter\":" << niter << ",\"nrounds\":" << nrounds << ",\"xgboost\":\"" << major << "."
      << minor << "." << patch << "\"}\n";
    XGBoosterFree(fit);
    XGDMatrixFree(dm);
  } catch (const std::exception &e) {
    std::cerr << "xgb_harness: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
