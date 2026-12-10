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

/**
 * Parameter point with MS = 1 TeV, tan(beta) = 10 and given masses
 * (in units of MS).
 */
Parameters make_point_masses(double mQ3, double mU3, double mD3, double mu, double mA)
{
   const double MS = 1000;
   const double tb = 10;
   const double beta = std::atan(tb);
   const double v = 245.;

   Parameters p;
   p.scale = MS;
   p.mu    = mu*MS;
   p.g1    = 0.448494;
   p.g2    = 0.607902;
   p.g3    = 1.05733;
   p.vu    = v*std::sin(beta);
   p.vd    = v*std::cos(beta);
   p.mq2   = std::pow(mQ3*MS, 2)*RM33::Identity();
   p.mu2   = std::pow(mU3*MS, 2)*RM33::Identity();
   p.md2   = std::pow(mD3*MS, 2)*RM33::Identity();
   p.ml2   = 1.3*MS*MS*RM33::Identity();
   p.me2   = 0.7*MS*MS*RM33::Identity();
   p.Au.setZero();
   p.Ad.setZero();
   p.Ae.setZero();
   p.Au(2,2) = 1.5*MS;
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
   p.MA    = mA*MS;
   p.validate(false);

   return p;
}

double threshold(const Parameters& p, ThresholdCouplingOrders order)
{
   return ThresholdCalculator(p, false).getThresholdCorrection(
      order, RenSchemes::DRBARPRIME, 1);
}

} // anonymous namespace

/// O(at^2) threshold correction for generic masses.  The reference
/// values are the generic expression of FlexibleSUSY
/// (meta/SM/HSSUSY_corrections.m, lambda2LHSSAlphaT2Generic, without
/// mass shifts), normalized such that it is equal to LAMBDA_YT6.  Points
/// 1, 2 (mu = mQ3) and 4 (mA = 2 mQ3) are removable singularities of the
/// expression; there the limit is used, calculated with 250 digits.
TEST_CASE("test_lambda_yt6_generic_masses")
{
   const struct { double MS, ru, ma, tb, xt, mu, expected; } data[] = {
      {5000, 1.2, 1  , 20,  1.5,  1  ,  15.0039232394732714},
      {5000, 0.5, 0.3, 20,  1.5,  1  , -21.6914501473864847},
      {2000, 2  , 0.7,  5, -2  ,  1.3, 105.522681281871977 },
      {1000, 1.5, 2  , 10,  1  , -0.5,  25.3078200594557677},
   };

   for (const auto& d: data) {
      const auto p = make_point(d.MS, d.ru, d.ma, d.tb, d.xt, d.mu);
      INFO("MS = " << d.MS << ", mU3^2/mQ3^2 = " << d.ru << ", mA/MS = " << d.ma
           << ", tb = " << d.tb << ", Xt/MS = " << d.xt << ", mu/MS = " << d.mu);
      // points 1, 2 and 4 are evaluated via extrapolation from nearby
      // non-degenerate points, see eval_regularized()
      CHECK_CLOSE(threshold(p, ThresholdCouplingOrders::LAMBDA_YT6), d.expected, 5e-4);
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

   const struct { double ru, ma, mu; } data[] = {
      {1.2, 1.0, 1.0},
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
         CHECK_CLOSE(t1, t2, 1e-5);
      }
   }
}

/// Threshold corrections for degenerate masses and at the thresholds
/// Delta(mA^2,m1^2,m2^2) = 0 of the Phi(x,y,z) functions, where the
/// expressions for general masses are of the form 0/0.  The reference
/// values are the limits of the expressions for general masses,
/// calculated with 250 digits.  (mL3^2 = 1.3 MS^2, mE3^2 = 0.7 MS^2)
TEST_CASE("test_threshold_corrections_degenerate_limits")
{
   const ThresholdCouplingOrders orders[] = {
      ThresholdCouplingOrders::LAMBDA_YB6,
      ThresholdCouplingOrders::LAMBDA_YT6,
      ThresholdCouplingOrders::LAMBDA_YTAU6,
      ThresholdCouplingOrders::LAMBDA_YT2_YB4,
      ThresholdCouplingOrders::LAMBDA_YT4_YB2,
   };

   const struct { const char* name; double mQ3, mU3, mD3, mu, mA; double expected[5]; } data[] = {
      {"mu = mQ3",                    1, 1.3, 0.8, 1, 0.55, {6564768.97525446, 37.089768878253752, -1227968.0861316516, 13764.58490315561, 11981.559050624647}},
      {"mu = mU3",                    1, 1.3, 0.8, 1.3, 0.55, {-10878878.63163442, 32.329432523224035, -6649270.0288578243, 75887.790966136126, 14806.866290389128}},
      {"mu = mD3",                    1, 1.3, 0.8, 0.8, 0.55, {4376391.1911122276, 42.374529120696401, -350842.46044469504, 8042.4317131944881, 10799.591008286007}},
      {"mU3 = mQ3",                   1, 1, 0.8, 1.6, 0.55, {-134630779.07418703, -2.1063323058234723, -28991961.588710549, -170812.87362614057, 19009.113108065158}},
      {"mD3 = mQ3",                   1, 1.3, 1, 1.6, 0.55, {-69237523.801746704, 30.602685032027339, -28991961.588710549, 165893.7296262059, 17548.243925485478}},
      {"mA = mu",                     1, 1.3, 0.8, 1.6, 1.6, {-95568741.17589694, 30.862817545432094, -4372192.4817147866, 1133452.0358952485, 12464.598910271681}},
      {"mA = 2 mQ3",                  1, 1.3, 0.8, 1.6, 2, {-10908430.346019862, 31.702537065860992, 10921141.10065515, 1434635.1142218287, 11411.786459935766}},
      {"mA = mQ3 + mU3",              1, 1.3, 0.8, 1.6, 2.3, {85417199.077487999, 32.421378262298586, 25868381.991380901, 1642686.8901399341, 10797.849471731125}},
      {"mA = mQ3 + mD3",              1, 1.3, 0.8, 1.6, 1.8, {-59158154.615607807, 31.260294408859596, 2665005.6001540684, 1287630.5318325574, 11898.492713488087}},
      {"mA = mU3 - mQ3",              1, 1.3, 0.8, 1.6, 0.3, {-121797107.25715968, 31.832080915032447, -35842855.918445244, -12430.186643827619, 23668.277695477794}},
      {"mA = mU3 + mD3",              1, 1.3, 0.8, 1.6, 2.1, {17912781.30291097, 31.936121471086117, 15547257.296196285, 1505586.4720185159, 11193.140715298225}},
      {"mU3 = mQ3 = mD3",             1, 1, 1, 1.6, 0.55, {-69237523.801746704, -2.1063323058234723, -28991961.588710549, -61449.130083449942, 17643.627863182551}},
      {"mu = mQ3 = mD3",              1, 1.3, 1, 1, 0.55, {2496946.1872033323, 37.089768878253752, -1227968.0861316516, 5937.1773889233268, 11343.718410101241}},
      {"all degenerate",              1, 1, 1, 1, 1, {1693938.8491511361, -4.2230237180388103, -112012.45376923595, 31828.143817858293, 7269.1968034061813}},
      {"mU3/mQ3 = sqrt(1.02/0.98)",   1, 1.0202040612204082, 0.8, 1.6, 0.55, {-134630779.07418703, 0.1493376178823754, -28991961.588710549, -146070.40729381505, 18994.199283061968}},
      {"mu = mL3",                    1, 1.3, 0.8, 1.1401754250991380, 0.55, {4102348.3551445599, 34.417426391264954, -2770190.3833057079, 32473.210835298153, 13152.807356158724}},
      {"mu = mE3",                    1, 1.3, 0.8, 0.83666002653407556, 0.55, {4929898.4445636268, 41.275756545931621, -447010.71486873569, 7952.0905570182402, 10971.376335858873}},
   };

   for (const auto& d: data) {
      const auto p = make_point_masses(d.mQ3, d.mU3, d.mD3, d.mu, d.mA);
      for (int i = 0; i < 5; ++i) {
         INFO(d.name << ", order = " << static_cast<int>(orders[i]));
         CHECK_CLOSE(threshold(p, orders[i]), d.expected[i], 5e-4);
      }
   }
}
