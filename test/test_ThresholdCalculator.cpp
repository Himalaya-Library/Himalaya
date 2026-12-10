#include "doctest.h"
#include "himalaya/mh2_eft/ThresholdCalculator.hpp"
#include <cmath>

#define CHECK_CLOSE(a,b,eps) CHECK((a) == doctest::Approx(b).epsilon(eps))

using namespace himalaya;
using namespace himalaya::mh2_eft;

namespace {

/**
 * Parameter point with non-degenerate soft-breaking masses.
 *
 * @param MS SUSY scale (= renormalization scale)
 * @param ru mU3^2/mQ3^2
 * @param ma mA/MS
 * @param tb tan(beta)
 * @param xt Xt/MS
 * @param mu mu/MS
 */
Parameters make_point(double MS, double ru, double ma, double tb, double xt, double mu)
{
   const double beta = std::atan(tb);
   const double v = 245.;
   const double m2 = MS*MS;

   Parameters p;
   p.scale = MS;
   p.mu    = mu*MS;
   p.g1    = 0.448494;
   p.g2    = 0.607902;
   p.g3    = 1.05733;
   p.vu    = v*std::sin(beta);
   p.vd    = v*std::cos(beta);
   p.mq2   = m2*RM33::Identity();
   p.md2   = 1.5*m2*RM33::Identity();
   p.mu2   = ru*m2*RM33::Identity();
   p.ml2   = 1.3*m2*RM33::Identity();
   p.me2   = 0.7*m2*RM33::Identity();
   p.Au.setZero();
   p.Ad.setZero();
   p.Ae.setZero();
   p.Au(2,2) = xt*MS + p.mu/tb;
   p.Ad(2,2) = -0.8*MS;
   p.Ae(2,2) = 1.1*MS;
   p.Yu.setZero();
   p.Yd.setZero();
   p.Ye.setZero();
   p.Yu(2,2) = 0.8;
   p.Yd(2,2) = 0.3;
   p.Ye(2,2) = 0.1;
   p.M1    = 0.4*MS;
   p.M2    = 0.6*MS;
   p.MG    = 1.7*MS;
   p.MA    = ma*MS;
   p.validate(false);

   return p;
}

double threshold(const Parameters& p, ThresholdCouplingOrders order)
{
   return ThresholdCalculator(p, false).getThresholdCorrection(
      order, RenSchemes::DRBARPRIME, 1);
}

} // anonymous namespace

/// O(at^2) threshold correction for generic masses, compared to the
/// generic expression of FlexibleSUSY (meta/SM/HSSUSY_corrections.m,
/// lambda2LHSSAlphaT2Generic), evaluated with Mathematica at the same
/// shifted masses as in Himalaya (mQ3^2*1.02, mU3^2*0.98, mu^2*1.03,
/// unshifted mA), normalized such that it is equal to LAMBDA_YT6
TEST_CASE("test_lambda_yt6_generic_masses")
{
   const struct { double MS, ru, ma, tb, xt, mu, expected; } data[] = {
      {5000, 1.2, 1  , 20,  1.5,  1  ,  14.4033376554918605},
      {5000, 0.5, 0.3, 20,  1.5,  1  , -22.2111160052605457},
      {2000, 2  , 0.7,  5, -2  ,  1.3, 104.764142478627035 },
      {1000, 1.5, 2  , 10,  1  , -0.5,  24.7411471766869892},
   };

   for (const auto& d: data) {
      const auto p = make_point(d.MS, d.ru, d.ma, d.tb, d.xt, d.mu);
      INFO("MS = " << d.MS << ", mU3^2/mQ3^2 = " << d.ru << ", mA/MS = " << d.ma
           << ", tb = " << d.tb << ", Xt/MS = " << d.xt << ", mu/MS = " << d.mu);
      CHECK_CLOSE(threshold(p, ThresholdCouplingOrders::LAMBDA_YT6), d.expected, 2e-6);
   }
}

/// The dimensionless threshold corrections must not change if all
/// masses (including the renormalization scale) are scaled by the
/// same factor.
TEST_CASE("test_threshold_corrections_scale_invariance")
{
   const ThresholdCouplingOrders orders[] = {
      ThresholdCouplingOrders::LAMBDA_YB6,
      ThresholdCouplingOrders::LAMBDA_YT6,
      ThresholdCouplingOrders::LAMBDA_YTAU6,
      ThresholdCouplingOrders::LAMBDA_YT2_YB4,
      ThresholdCouplingOrders::LAMBDA_YT4_YB2,
      ThresholdCouplingOrders::LAMBDA_YTAU4_YB2,
      ThresholdCouplingOrders::LAMBDA_YTAU2_YB4,
   };

   // note: mu = mQ3 is avoided, because LAMBDA_YB6, LAMBDA_YT2_YB4
   // and LAMBDA_YT4_YB2 are NaN in that limit
   const struct { double ru, ma, mu; } data[] = {
      {1.2, 1.0, 1.1},
      {0.5, 0.3, 0.8},
      {2.0, 1.4, 1.3},
   };

   for (const auto order: orders) {
      for (const auto& d: data) {
         const auto p1 = make_point(1000, d.ru, d.ma, 10, 1.5, d.mu);
         const auto p2 = make_point(10000, d.ru, d.ma, 10, 1.5, d.mu);
         const double t1 = threshold(p1, order);
         const double t2 = threshold(p2, order);
         INFO("order = " << static_cast<int>(order) << ", mU3^2/mQ3^2 = " << d.ru
              << ", mA/MS = " << d.ma << ", mu/MS = " << d.mu);
         CHECK(std::isfinite(t1));
         CHECK_CLOSE(t1, t2, 1e-6);
      }
   }
}
