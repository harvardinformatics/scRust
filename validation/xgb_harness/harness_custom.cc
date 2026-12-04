// Stand-in for the R package's src/xgboost_custom.cc in the xgboost harness (build.sh): the same
// definitions without R. Messages go to stderr instead of R's console; CheckNAN is ISNAN's test;
// LogGamma uses the C library's lgamma instead of R's lgammafn (neither is reached by
// binary:logistic, logloss, ColMaker or prune). Also defines the gradient observer that build.sh
// inserts into Learner::UpdateOneIter (null unless the harness sets it).

#include <xgboost/logging.h>

#include <cmath>
#include <cstddef>
#include <cstdio>

#include "../../src/common/random.h"

extern "C" {
void (*xgboost_harness_gradient_hook)(int, const void *, std::size_t, const float *,
                                      std::size_t) = nullptr;
}

namespace dmlc {
void CustomLogMessage::Log(const std::string &msg) { std::fprintf(stderr, "%s\n", msg.c_str()); }
}  // namespace dmlc

namespace xgboost {
ConsoleLogger::~ConsoleLogger() {
  if (cur_verbosity_ == LogVerbosity::kIgnore || cur_verbosity_ <= GlobalVerbosity()) {
    dmlc::CustomLogMessage::Log(log_stream_.str());
  }
}
TrackerLogger::~TrackerLogger() { dmlc::CustomLogMessage::Log(log_stream_.str()); }
}  // namespace xgboost

namespace xgboost {
namespace common {
bool CheckNAN(double v) { return std::isnan(v); }
#if !defined(XGBOOST_USE_CUDA)
double LogGamma(double v) { return std::lgamma(v); }
#endif  // !defined(XGBOOST_USE_CUDA)
}  // namespace common
}  // namespace xgboost
