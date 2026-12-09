#include "doctest.h"

#include "himalaya/HierarchyCalculator.hpp"

#include <cmath>

#include <Eigen/Core>

namespace {

/**
 * Parameter point with large stop mixing parameter Xt and
 * user-given, nearly degenerate stop masses Mst2 = Mst1*(1 + r).
 */
himalaya::Parameters make_point(double r)
{
   const double MS = 2000., MS2 = MS*MS, tb = 20., beta = std::atan(tb);

   himalaya::Parameters p;
   p.scale = MS;
   p.mu = MS;
   p.g1 = 0.46;
   p.g2 = 0.65;
   p.g3 = 1.166;
   p.vd = 246*std::cos(beta);
   p.vu = 246*std::sin(beta);
   p.mq2 << MS2, 0, 0, 0, MS2, 0, 0, 0, MS2;
   p.md2 = p.mq2;
   p.mu2 = p.mq2;
   p.ml2 = p.mq2;
   p.me2 = p.mq2;
   p.Au(2,2) = 2*MS + p.mu/tb;
   p.Yu(2,2) = 0.862;
   p.Yd(2,2) = 0.133;
   p.Ye(2,2) = 0.101;
   p.MA = MS;
   p.M1 = MS;
   p.M2 = MS;
   p.MG = 1.2*MS;
   p.MSt << MS, MS*(1 + r);
   p.s2t = 0;
   p.theta_t = 0;

   return p;
}

} // anonymous namespace

// For nearly degenerate stop masses the H3m -> DR' shift must be
// calculated in the degenerate limit, where the exact expression
// suffers from large numerical cancellations.  The result must be
// continuous when the stop masses approach each other.
TEST_CASE("test_H3m_shift_nearly_degenerate_stops")
{
   himalaya::HierarchyCalculator hc_ref(make_point(1e-3), false);
   const auto ho_ref = hc_ref.calculateDMh3L(false);
   const Eigen::Matrix2d shift_ref = ho_ref.getDMhDRbarPrimeToH3mShift();

   for (const double r: {1e-7, 3e-7, 1e-6, 3e-6, 1e-5}) {
      INFO("relative stop mass splitting r = " << r);

      himalaya::HierarchyCalculator hc(make_point(r), false);
      const auto ho = hc.calculateDMh3L(false);

      CHECK(ho.getSuitableHierarchy() == ho_ref.getSuitableHierarchy());

      const Eigen::Matrix2d shift = ho.getDMhDRbarPrimeToH3mShift();
      CHECK((shift - shift_ref).norm() < 0.01*shift_ref.norm());

      CHECK(ho.getDLambdaNonLog() == doctest::Approx(ho_ref.getDLambdaNonLog()).epsilon(0.01));
      CHECK(ho.getDLambdaH3m() == doctest::Approx(ho_ref.getDLambdaH3m()).epsilon(0.01));
   }
}
