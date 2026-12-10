#include "doctest.h"
#include "himalaya/mh2_eft/ThresholdCalculator.hpp"
#include "himalaya/mh2_eft/ThresholdLoopFunctions.hpp"
#include "himalaya/misc/Constants.hpp"
#include "himalaya/misc/Li2.hpp"
#include "himalaya/misc/Powers.hpp"
#include <cmath>
#include <complex>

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

/**
 * Parameter point with MS = 1 TeV and given tan(beta), Xt, Xb and mu
 * (in units of MS), with Au = Xt + mu/tan(beta), Ad = Xb + mu*tan(beta),
 * Ae = mu*tan(beta).  The masses are not degenerate:
 * (mQ3, mU3, mD3, mL3, mE3, mA) = (1, 1.3, 0.8, 1.2, 0.9, 0.55) MS.
 */
Parameters make_point_mixing(double tb, double xt, double xb, double mu)
{
   const double MS = 1000;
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
   p.mq2   = MS*MS*RM33::Identity();
   p.mu2   = 1.69*MS*MS*RM33::Identity();
   p.md2   = 0.64*MS*MS*RM33::Identity();
   p.ml2   = 1.44*MS*MS*RM33::Identity();
   p.me2   = 0.81*MS*MS*RM33::Identity();
   p.Au.setZero();
   p.Ad.setZero();
   p.Ae.setZero();
   p.Au(2,2) = xt*MS + p.mu/tb;
   p.Ad(2,2) = xb*MS + p.mu*tb;
   p.Ae(2,2) = p.mu*tb;
   p.Yu.setZero();
   p.Yd.setZero();
   p.Ye.setZero();
   p.Yu(2,2) = 0.8;
   p.Yd(2,2) = 0.3;
   p.Ye(2,2) = 0.1;
   p.M1    = MS;
   p.M2    = MS;
   p.MG    = MS;
   p.MA    = 0.55*MS;
   p.validate(false);

   return p;
}

double threshold(const Parameters& p, ThresholdCouplingOrders order)
{
   return ThresholdCalculator(p, false).getThresholdCorrection(
      order, RenSchemes::DRBARPRIME, 1);
}

/// threshold loop functions from [1504.05200] Eq.(14)
double f1HD(double x) noexcept
{
   const double x2 = pow2(x);
   const double den = 1 - x2;

   if (std::abs(den) < 1e-5)
      return -1;

   return x2/den * std::log(x2);
}

/// threshold loop functions from [1504.05200] Eq.(15)
double f2HD(double x) noexcept
{
   const double x2 = pow2(x);
   const double den = 1 - x2;

   if (std::abs(den) < 1e-5)
      return 0.5;

   return (1 + x2/den * std::log(x2))/den;
}

/// threshold loop functions from [1504.05200] Eq.(17)
double f3HD(double x) noexcept
{
   const double x2 = pow2(x);
   const double den = 1 - x2;
   const std::complex<double> cden = den;

   if (std::abs(den) < 1e-5)
      return -9./4;

   const double logx2 = std::log(x2);

   const std::complex<double> result =
      (-1 + x2*(2 + 2*x2))/pow2(den) * (
         logx2*std::log(cden) + dilog(x2) - z2 - x2*logx2);

   return result.real();
}

/**
 * 2-loop threshold correction to lambda O(at^2) from SUSYHD
 * [1504.05200] Eq.(21).
 *
 * @note Only valid for mQ3 = mU3!
 *
 * @note Multiplied by a factor 2 in order to match the convention of
 * LTM.
 *
 * @param p MSSM DR'-bar parameters
 * @param omitLogs factor which multiplies the log(mst^2/Q^2) terms
 *
 * @return 2-loop threshold correction O(at^2)
 */
double delta_lambda_yt6_SUSYHD(const Parameters& p, int omitLogs)
{
   const double tb = p.vu/p.vd;
   const double v2 = pow2(p.vu) + pow2(p.vd);
   const double mQ32 = p.mq2(2,2);
   const double mU32 = p.mu2(2,2);
   const double mQ3 = std::sqrt(mQ32);
   const double mU3 = std::sqrt(mU32);
   const double Xt = p.Au(2,2) - p.mu/tb;
   const double mst2 = mQ3 * mU3;
   const double mst = std::sqrt(mst2);
   const double xt = Xt/mst;
   const double muhat = p.mu/mst;
   const double beta = std::atan(tb);
   const double cb2 = pow2(p.vd)/v2;
   const double sb2 = pow2(p.vu)/v2;
   const double s2b = std::sin(2*beta);
   const double Q2 = pow2(p.scale);
   const double lmst2Q2 = omitLogs*std::log(mst2/Q2);

   const double dlam =
      (3*(0.5 - 8.34993159891064*cb2 - 4*lmst2Q2 + 13*cb2*lmst2Q2 +
       12.*cb2*(0.04173653333333327 + lmst2Q2)*xt*((2*muhat)/s2b + xt) -
       8*f1HD(muhat) + 4*f3HD(muhat) + 3*pow2(lmst2Q2) -
       3*cb2*pow2(lmst2Q2) + 6*pow2(muhat) - 6*lmst2Q2*pow2(muhat) -
       2*f1HD(muhat)*pow2(muhat) + 3*f2HD(muhat)*pow2(muhat) +
       3.*cb2*(0.04173653333333327 + lmst2Q2)*pow2((2*muhat)/s2b + xt) +
       pow2(xt)*(-7 + 19.6878144*cb2 + 27*lmst2Q2 - 24*cb2*lmst2Q2 +
          4*f1HD(muhat) - 4*f2HD(muhat) - 6*pow2(muhat) +
          6*lmst2Q2*pow2(muhat) - 6*f1HD(muhat)*pow2(muhat) -
          6*f2HD(muhat)*pow2(muhat) -
          3.*cb2*(0.007049244444444251 + lmst2Q2)*pow2((2*muhat)/s2b + xt))
        - 2.*cb2*(-0.4373952000000001 + lmst2Q2)*((2*muhat)/s2b + xt)*
        pow3(xt) + ((22 - 25*cb2 - 26*lmst2Q2 + 24*cb2*lmst2Q2 -
            2*f1HD(muhat) + 2*f2HD(muhat) + 4*pow2(muhat) -
            4*lmst2Q2*pow2(muhat) + 4*f1HD(muhat)*pow2(muhat) +
            2*f2HD(muhat)*pow2(muhat) +
            (2.*cb2*(-0.04145706666666671 + lmst2Q2)*
               pow2(2.*muhat + s2b*xt))/pow2(s2b))*pow4(xt))/4. -
       ((-1 + cb2)*(-1 + lmst2Q2)*pow6(xt))/2.))/sb2;

   return 2*dlam;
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
/// The threshold corrections that depend on the squark mass msq of
/// the first two generations and the sbottoms are invariant under a
/// common rescaling of all mass parameters, because msq is built from
/// the soft-breaking parameters only (D-terms and the bottom mass
/// broke this before at O(v^2/MS^2)).
TEST_CASE("test_msq_threshold_corrections_scale_invariance")
{
   const ThresholdCouplingOrders orders[] = {
      ThresholdCouplingOrders::G3_AS,
      ThresholdCouplingOrders::YT_AS2,
      ThresholdCouplingOrders::LAMBDA_AT_AS2,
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
         CHECK_CLOSE(t1, t2, 1e-10);
      }
   }

   // DR' -> MS-bar shift of the 3-loop correction to lambda
   for (const auto& d: data) {
      const auto p1 = make_point(1000, d.ru, d.ma, 10, 1.5, d.mu);
      const auto p2 = make_point(10000, d.ru, d.ma, 10, 1.5, d.mu);
      const double t1 = ThresholdCalculator(p1, false).getDRbarPrimeToMSbarShift(3, 1, 1);
      const double t2 = ThresholdCalculator(p2, false).getDRbarPrimeToMSbarShift(3, 1, 1);
      INFO("DR' -> MS-bar shift, mU3^2/mQ3^2 = " << d.ru << ", mA/MS = " << d.ma << ", mu/MS = " << d.mu);
      CHECK_CLOSE(t1, t2, 1e-10);
   }
}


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
      {"mu = mQ3",                    1, 1.3, 0.8, 1, 0.55, {6564768.97525446, 37.089768878253752, -1227968.0861316516, 190618.17147012537, 15850.170340717825}},
      {"mu = mU3",                    1, 1.3, 0.8, 1.3, 0.55, {-10878878.63163442, 32.329432523224035, -6649270.0288578243, 233211.49088300984, 17284.575445237909}},
      {"mu = mD3",                    1, 1.3, 0.8, 0.8, 0.55, {4376391.1911122276, 42.374529120696401, -350842.46044469504, 122742.43457694898, 14858.425382823148}},
      {"mU3 = mQ3",                   1, 1, 0.8, 1.6, 0.55, {-134630779.07418703, -2.1063323058234723, -28991961.588710549, -445253.85625788802, 19448.331158377931}},
      {"mD3 = mQ3",                   1, 1.3, 1, 1.6, 0.55, {-69237523.801746704, 30.602685032027339, -28991961.588710549, -57770.21580837864, 16610.243235221192}},
      {"mA = mu",                     1, 1.3, 0.8, 1.6, 1.6, {-95568741.17589694, 30.862817545432094, -4372192.4817147866, 858928.24804743073, 12440.94112839433}},
      {"mA = 2 mQ3",                  1, 1.3, 0.8, 1.6, 2, {-10908430.346019862, 31.702537065860992, 10921141.10065515, 1160111.3263740109, 11388.128678058415}},
      {"mA = mQ3 + mU3",              1, 1.3, 0.8, 1.6, 2.3, {85417199.077487999, 32.421378262298586, 25868381.991380901, 1368163.1022921163, 10774.191689853775}},
      {"mA = mQ3 + mD3",              1, 1.3, 0.8, 1.6, 1.8, {-59158154.615607807, 31.260294408859596, 2665005.6001540684, 1013106.7439847396, 11874.834931610736}},
      {"mA = mU3 - mQ3",              1, 1.3, 0.8, 1.6, 0.3, {-121797107.25715968, 31.832080915032447, -35842855.918445244, -286953.9744916454, 23644.619913600444}},
      {"mA = mU3 + mD3",              1, 1.3, 0.8, 1.6, 2.1, {17912781.30291097, 31.936121471086117, 15547257.296196285, 1231062.6841706981, 11169.482933420875}},
      {"mU3 = mQ3 = mD3",             1, 1, 1, 1.6, 0.55, {-69237523.801746704, -2.1063323058234723, -28991961.588710549, -285030.27030196415, 17109.151674985058}},
      {"mu = mQ3 = mD3",              1, 1.3, 1, 1, 0.55, {2496946.1872033323, 37.089768878253752, -1227968.0861316516, 108370.41062084241, 14072.009118774036}},
      {"all degenerate",              1, 1, 1, 1, 1, {1693938.8491511361, -4.2230237180388103, -112012.45376923595, 134291.59341785829, 10395.721091406181}},
      {"mU3/mQ3 = sqrt(1.02/0.98)",   1, 1.0202040612204082, 0.8, 1.6, 0.55, {-134630779.07418703, 0.1493376178823754, -28991961.588710549, -420517.10306690868, 19387.317475454752}},
      {"mu = mL3",                    1, 1.3, 0.8, 1.1401754250991380, 0.55, {4102348.3551445599, 34.417426391264954, -2770190.3833057079, 228616.0535628319, 16525.547507469825}},
      {"mu = mE3",                    1, 1.3, 0.8, 0.83666002653407556, 0.55, {4929898.4445636268, 41.275756545931621, -447010.71486873569, 135018.39726142623, 15043.114055338662}},
   };

   for (const auto& d: data) {
      const auto p = make_point_masses(d.mQ3, d.mU3, d.mD3, d.mu, d.mA);
      for (int i = 0; i < 5; ++i) {
         INFO(d.name << ", order = " << static_cast<int>(orders[i]));
         CHECK_CLOSE(threshold(p, orders[i]), d.expected[i], 5e-4);
      }
   }
}

/// O(at*ab) threshold corrections for general masses, compared to the
/// generic expression of FlexibleSUSY (meta/SM/HSSUSY_corrections.m,
/// lambda2LHSSAlphaTAlphaBGeneric, without mass shifts), evaluated with
/// Mathematica, normalized such that it is equal to LAMBDA_YT4_YB2
/// (coefficient of gb^2 gt^4) and LAMBDA_YT2_YB4 (gb^4 gt^2)
TEST_CASE("test_lambda_yt_yb_generic_masses")
{
   const struct { double tb, xt, xb, mu, yt4yb2, yt2yb4; } data[] = {
      {10,  0.7, -0.6,  1.6, 36126.838336429595, -267753.00409105816},
      {10, -0.7,  0.6, -1.6, 36126.838336429595, -267753.00409105816},
      {10,  0.7, -0.6, -1.6, 30455.45569928718 , -304068.61856329703},
      {10,  0  ,  1  ,  1.6, 19108.611853042534, -326295.07461179135},
      {10,  0  , -1  ,  1.6, 16081.81824094889 , -188834.3869604599 },
      {10,  0  ,  1  , -1.6, 16081.81824094889 , -188834.3869604599 },
      { 3,  1  ,  0.5,  1.6, 1313.8326021801863, -5218.100708154808 },
      { 3, -1  , -0.5, -1.6, 1313.8326021801863, -5218.100708154808 },
   };

   for (const auto& d: data) {
      INFO("tb = " << d.tb << ", Xt/MS = " << d.xt << ", Xb/MS = " << d.xb << ", mu/MS = " << d.mu);
      const auto p = make_point_mixing(d.tb, d.xt, d.xb, d.mu);
      CHECK_CLOSE(threshold(p, ThresholdCouplingOrders::LAMBDA_YT4_YB2), d.yt4yb2, 1e-9);
      CHECK_CLOSE(threshold(p, ThresholdCouplingOrders::LAMBDA_YT2_YB4), d.yt2yb4, 1e-9);
   }
}

/// The threshold corrections of O(yt^n yb^m ytau^k) are invariant
/// under (mu, At, Ab, Atau) -> -(mu, At, Ab, Atau)
TEST_CASE("test_threshold_corrections_mu_sign_symmetry")
{
   const ThresholdCouplingOrders orders[] = {
      ThresholdCouplingOrders::LAMBDA_AT,
      ThresholdCouplingOrders::LAMBDA_YB4,
      ThresholdCouplingOrders::LAMBDA_YTAU4,
      ThresholdCouplingOrders::LAMBDA_YB6,
      ThresholdCouplingOrders::LAMBDA_YT6,
      ThresholdCouplingOrders::LAMBDA_YTAU6,
      ThresholdCouplingOrders::LAMBDA_YT2_YB4,
      ThresholdCouplingOrders::LAMBDA_YT4_YB2,
      ThresholdCouplingOrders::YT_YT,
      ThresholdCouplingOrders::YT_YB,
      ThresholdCouplingOrders::YB_YT,
      ThresholdCouplingOrders::YB_YB,
      ThresholdCouplingOrders::VEV_YT2,
      ThresholdCouplingOrders::VEV_YB2,
   };

   const struct { double tb, xt, xb, mu; } data[] = {
      {10, 0.7, -0.6, 1.6},
      {10, 0  ,  1  , 1.6},
      { 3, 1  ,  0.5, 0.9},
      {20, 2  ,  1.5, 1  },
   };

   for (const auto& d: data) {
      const auto p1 = make_point_mixing(d.tb,  d.xt,  d.xb,  d.mu);
      const auto p2 = make_point_mixing(d.tb, -d.xt, -d.xb, -d.mu);
      for (const auto o: orders) {
         INFO("order = " << static_cast<int>(o) << ", tb = " << d.tb << ", Xt/MS = " << d.xt
              << ", Xb/MS = " << d.xb << ", mu/MS = " << d.mu);
         CHECK_CLOSE(threshold(p1, o), threshold(p2, o), 1e-10);
      }
   }
}

/// 1-loop threshold corrections to yt (yb) of O(yb^2) (O(yt^2)),
/// compared to the expression of FlexibleSUSY for yb
/// (meta/SM/HSSUSY_corrections.m, ybMSSM, Bagnaschi et al.,
/// arXiv:1703.08166), and the corresponding expression for yt
/// obtained by exchanging t <-> b and tan(beta) <-> cot(beta).  The
/// Higgs field renormalization contributes Xb^2 (Xt^2) terms only.
TEST_CASE("test_yukawa_thresholds_yt_yb")
{
   using namespace himalaya::mh2_eft::threshold_loop_functions;

   const struct { double tb, xt, xb, mu; } data[] = {
      {10, 0.7, -0.6, 1.6},
      {10, 0  ,  1  , 1.6},
      { 3, 1  ,  0.5, 0.9},
      {20, 2  ,  1.5, -1 },
   };

   for (const auto& d: data) {
      INFO("tb = " << d.tb << ", Xt/MS = " << d.xt << ", Xb/MS = " << d.xb << ", mu/MS = " << d.mu);

      const auto p = make_point_mixing(d.tb, d.xt, d.xb, d.mu);
      const double sb2 = std::pow(std::sin(std::atan(d.tb)), 2);
      const double cb2 = 1 - sb2;
      const double mQ3 = 1, mU3 = 1.3, mD3 = 0.8, mA = 0.55; // in units of MS = Q
      const double lmu = std::log(d.mu*d.mu), lmA = std::log(mA*mA);

      const double dybyt =
         0.25*lmu + 0.125*cb2*(2*lmA - 1) + sb2*(lmA - 1)
         + 0.5*F6(mU3/std::abs(d.mu)) + d.xt*d.tb/(2*d.mu)*F9(mQ3/std::abs(d.mu), mU3/std::abs(d.mu))
         - 0.25*sb2*d.xt*d.xt/(mQ3*mU3)*F5(mQ3/mU3);

      const double dytyb =
         0.25*lmu + 0.125*sb2*(2*lmA - 1) + cb2*(lmA - 1)
         + 0.5*F6(mD3/std::abs(d.mu)) + d.xb/(d.tb*2*d.mu)*F9(mQ3/std::abs(d.mu), mD3/std::abs(d.mu))
         - 0.25*cb2*d.xb*d.xb/(mQ3*mD3)*F5(mQ3/mD3);

      CHECK_CLOSE(threshold(p, ThresholdCouplingOrders::YB_YT), dybyt, 1e-12);
      CHECK_CLOSE(threshold(p, ThresholdCouplingOrders::YT_YB), dytyb, 1e-12);
   }
}

/// O(atau^2) threshold correction for degenerate masses mL3 = mE3 =
/// |mu| = mA, where a dedicated expression is used, and for mL3 = mE3
/// with non-degenerate mu and mA.  The reference values are the limits
/// of the expression for general masses, calculated with 250 digits.
/// The correction is invariant under (mu, Atau) -> -(mu, Atau).
TEST_CASE("test_lambda_ytau6_degenerate")
{
   const struct { double tb, sgnmu, xtau, mL3, mE3, mu, mA, expected; } data[] = {
      {10,  1,  1.1, 1, 1   , 1  , 1   ,  6672.3135173127969},
      {10, -1, -1.1, 1, 1   , 1  , 1   ,  6672.3135173127969},
      { 3,  1,  1.1, 1, 1   , 1  , 1   ,   256.53755232754351},
      {10,  1,  2.5, 1, 1   , 1  , 1   , 18443.778602256386},
      {10, -1,  0.7, 1, 1   , 1  , 1   ,  1227.1728096185951},
      {10,  1,  1.1, 1, 1   , 1.6, 0.55,  5873.2793801333624},
      {10, -1, -2  , 1, 1.05, 0.8, 1.4 ,  8960.1944005310267},
   };

   for (const auto& d: data) {
      INFO("tb = " << d.tb << ", sgn(mu) = " << d.sgnmu << ", Xtau/MS = " << d.xtau << ", (mL3,mE3,|mu|,mA)/MS = ("
           << d.mL3 << "," << d.mE3 << "," << d.mu << "," << d.mA << ")");
      auto p = make_point_mixing(d.tb, 0, 0, d.sgnmu*d.mu);
      p.ml2 = std::pow(d.mL3*p.scale, 2)*RM33::Identity();
      p.me2 = std::pow(d.mE3*p.scale, 2)*RM33::Identity();
      p.MA = d.mA*p.scale;
      p.Ae(2,2) = d.xtau*p.scale + p.mu*d.tb;
      p.validate(false);

      // The expression for degenerate masses (mE3, |mu|, mA within 1%
      // of mL3) is accurate up to rounded coefficients.  Otherwise the
      // limit of the expression for general masses is calculated,
      // which is numerically less stable and platform dependent.
      const bool is_degenerate =
         std::abs(d.mE3 - d.mL3) + std::abs(d.mu - d.mL3) + std::abs(d.mA - d.mL3) < 1e-10;
      const double eps = is_degenerate ? 2e-6 : 1e-4;

      CHECK_CLOSE(threshold(p, ThresholdCouplingOrders::LAMBDA_YTAU6), d.expected, eps);

      // (mu, Atau) -> -(mu, Atau)
      auto pf = p;
      pf.mu = -p.mu;
      pf.Ae = -p.Ae;
      pf.validate(false);
      CHECK_CLOSE(threshold(pf, ThresholdCouplingOrders::LAMBDA_YTAU6), d.expected, eps);
   }
}

/// 2-loop threshold corrections for spectra, where several masses
/// are close to each other (relative distances of a few percent),
/// such that the limit of the expressions for general masses must be
/// calculated, but the evaluation points used for the extrapolation
/// must avoid further nearby masses.  The reference values are the
/// limits of the expressions for general masses, calculated with 250
/// digits.
TEST_CASE("test_threshold_corrections_mass_clusters")
{
   // masses in units of MS, mu signed
   const struct {
      double mQ3, mU3, mD3, mu, mA, mL3, mE3;
      double expected[5]; // YB6, YT6, YTAU6, YT2_YB4, YT4_YB2
   } data[] = {
      {0.99 , 1.3  , 1.02 ,  1    , 0.86 , 1.2, 0.9 , {227.19561606140634, 42.0465936384398, 8543.2578655064389, -64819.678120052351, 33250.863367206355}},
      {0.98 , 1    , 0.8  , -0.975, 0.92 , 1.2, 0.9 , {-10483.57296300141, -1.0145259216936008, 929.65081100199353, -40660.703562006718, 11476.844946937774}},
      {1    , 1.3  , 0.8  ,  1.025, 1.027, 1  , 0.98, {834.07319632880767, 42.336551612977505, 6935.2060868177093, -75303.853238323065, 34010.033486323372}},
      {1    , 1.3  , 0.8  ,  1.01 , 1    , 1  , 1.04, {658.83595434060203, 42.660744681904697, 7169.2979621141368, -73874.354492094932, 33524.273752203939}},
      {0.976, 0.938, 0.983, -1.215, 1    , 1.2, 0.9 , {12955.902728716734, -15.830399524500867, 464.04021080872899, -54446.14963666631, -2083.26899352249}},
   };

   const ThresholdCouplingOrders orders[] = {
      ThresholdCouplingOrders::LAMBDA_YB6,
      ThresholdCouplingOrders::LAMBDA_YT6,
      ThresholdCouplingOrders::LAMBDA_YTAU6,
      ThresholdCouplingOrders::LAMBDA_YT2_YB4,
      ThresholdCouplingOrders::LAMBDA_YT4_YB2,
   };

   // The expressions lose digits for nearly degenerate masses, the
   // result is platform dependent (e.g. with/without FMA).  The O(at^2)
   // correction at the 2nd point is small due to cancellations.
   const double eps[] = {1e-4, 1e-3, 1e-2, 1e-5, 1e-5};

   for (const auto& d: data) {
      const double tb = 10, xt = 1.5, xb = -0.8, xtau = 1.1;
      auto p = make_point_mixing(tb, xt, xb, d.mu);
      const double MS = p.scale;
      p.mq2 = std::pow(d.mQ3*MS, 2)*RM33::Identity();
      p.mu2 = std::pow(d.mU3*MS, 2)*RM33::Identity();
      p.md2 = std::pow(d.mD3*MS, 2)*RM33::Identity();
      p.ml2 = std::pow(d.mL3*MS, 2)*RM33::Identity();
      p.me2 = std::pow(d.mE3*MS, 2)*RM33::Identity();
      p.MA = d.mA*MS;
      p.Ae(2,2) = xtau*MS + p.mu*tb;
      p.validate(false);

      for (int i = 0; i < 5; ++i) {
         INFO("order " << i << ", (mQ3,mU3,mD3,mu,mA,mL3,mE3)/MS = (" << d.mQ3 << "," << d.mU3 << ","
              << d.mD3 << "," << d.mu << "," << d.mA << "," << d.mL3 << "," << d.mE3 << ")");
         CHECK_CLOSE(threshold(p, orders[i]), d.expected[i], eps[i]);
      }
   }
}

/// O(at^2) threshold correction for nearly degenerate masses mQ3 ~
/// mU3 ~ mA (where the SUSYHD expression for mQ3 = mU3 was used
/// before).  The reference values are the limits of the expression
/// for general masses, calculated with 250 digits.
TEST_CASE("test_lambda_yt6_nearly_degenerate")
{
   // masses in units of MS, mu signed
   const struct { double mQ3, mU3, mu, mA, expected; } data[] = {
      {1   , 1.05 ,  1.3, 0.97 , 7.4100593300968431},
      {0.98, 1    , -0.7, 1.04 , 9.7916062836063007},
      {1   , 1.02 ,  1  , 1    , 6.8852334659931321},
      {1   , 1.004,  1  , 0.997, 4.7822635040702697},
   };

   for (const auto& d: data) {
      const double tb = 10, xt = 1.5;
      auto p = make_point_mixing(tb, xt, 0, d.mu);
      const double MS = p.scale;
      p.mq2 = std::pow(d.mQ3*MS, 2)*RM33::Identity();
      p.mu2 = std::pow(d.mU3*MS, 2)*RM33::Identity();
      p.MA = d.mA*MS;
      p.validate(false);
      INFO("(mQ3,mU3,mu,mA)/MS = (" << d.mQ3 << "," << d.mU3 << "," << d.mu << "," << d.mA << ")");
      CHECK_CLOSE(threshold(p, ThresholdCouplingOrders::LAMBDA_YT6), d.expected, 1e-5);
   }
}

/// O(at^2) threshold correction for degenerate masses mQ3 = mU3 = mA
/// (calculated from the limit of the expression for general masses)
/// compared to the SUSYHD expression [1504.05200] Eq.(21).  For |mu|
/// = mQ3 the limit is numerically less precise.
TEST_CASE("test_lambda_yt6_SUSYHD")
{
   // mu and renormalization scale Q in units of MS
   const struct { double tb, xt, mu, Q; } data[] = {
      { 2, -3   , -3  , 1  },
      { 5,  2.45,  0.3, 1  },
      {10,  1.5 , -1.5, 0.6},
      {30, -1   ,  2  , 1.8},
      {50,  0   ,  0.1, 1  },
      {10,  3   ,  1.3, 1.5},
      {10,  1.5 ,  1  , 1  },
      { 2, -3   ,  1  , 1.8},
      {20,  2   , -1  , 0.6},
   };

   for (const auto& d: data) {
      auto p = make_point_mixing(d.tb, d.xt, 0, d.mu);
      const double MS = p.scale;
      p.mu2 = p.mq2;
      p.MA = MS;
      p.scale = d.Q*MS;
      p.validate(false);

      INFO("tb = " << d.tb << ", Xt/MS = " << d.xt << ", mu/MS = " << d.mu << ", Q/MS = " << d.Q);
      const double eps = std::abs(std::abs(d.mu) - 1) < 1e-3 ? 2e-3 : 1e-5;
      CHECK_CLOSE(threshold(p, ThresholdCouplingOrders::LAMBDA_YT6),
                  delta_lambda_yt6_SUSYHD(p, 1), eps);
   }
}


TEST_CASE("test_threshold_corrections_near_degenerate_masses")
{
   // The threshold corrections at points close to degenerate masses
   // (within the 1% windows, where a constant limit was used before),
   // compared to the expressions for general masses, evaluated with
   // 250 digits.  mU3 is chosen != mQ3, because otherwise
   // Parameters::validate() shifts mQ3 by a relative 1e-8.
   using TCO = ThresholdCouplingOrders;

   const struct {
      TCO order;
      double mQ3, mD3, m3, mL3, mE3, mu, mA, expected;
   } data[] = {
      {TCO::VEV_YB2,               1,  1.003,    1.7,    1.2,    0.8,   0.15,    1.3, 1.318540817486876},
      {TCO::VEV_YB2,               1,      1,    1.7,    1.2,    0.8,   0.15,    1.3, 1.3225},
      {TCO::VEV_YTAU2,             1,    0.7,    1.7,    1.2, 1.2036,   0.15,    1.3, 0.009231539714953966},
      {TCO::LAMBDA_YB4_G32,        1,  1.003,      1,    1.2,    0.8,   0.15,    1.3, 75.89710804358614},
      {TCO::LAMBDA_YB4_G32,    1.003,      1,    1.5,    1.2,    0.8,   0.15,    1.3, 0.20108314533695879},
      {TCO::LAMBDA_YB4_G32,        1,      1,    1.5,    1.2,    0.8,   0.15,    1.3, 0.069801262996721},
      {TCO::LAMBDA_YB4_G32,        1,    0.7,  1.003,    1.2,    0.8,   0.15,    1.3, 294.5132793353575},
      {TCO::LAMBDA_YB4_G32,      1.4,      1,  1.003,    1.2,    0.8,   0.15,    1.3, -44.64260521863988},
      {TCO::LAMBDA_YTAU4_YB2,    1.3, 1.3039,    1.7,    1.2,    0.8,   0.15,    1.3, 116.10541118801038},
      {TCO::LAMBDA_YTAU4_YB2,      1,    0.7,    1.7,    1.2, 1.2036,   0.15,    1.3, -47.68213623115238},
      {TCO::LAMBDA_YTAU4_YB2,    1.3, 1.3039,    1.7,    1.2, 1.1964,   0.15,    1.3, 80.4505369469805},
      {TCO::LAMBDA_YTAU2_YB4,    1.3, 1.3039,    1.7,    1.2,    0.8,   0.15,    1.3, 0.8451698797991287},
      {TCO::LAMBDA_YTAU2_YB4,      1,    0.7,    1.7,    1.2, 1.2036,   0.15,    1.3, -25.558771534943535},
      {TCO::LAMBDA_YTAU2_YB4,    1.3, 1.3039,    1.7,    1.2, 1.1964,   0.15,    1.3, 22.831258425422625},
      {TCO::LAMBDA_YB6,            1,  1.005,    1.7,    1.2,    0.8,  0.995, 1.0025, 1659990.2531871155},
      {TCO::LAMBDA_YB6,            1,  1.005,    1.7,    1.2,    0.8, -0.995, 1.0025, 697717.8621681151},
      {TCO::LAMBDA_YB6,            1,  1.005,    1.7,    1.2,    0.8,      1,      1, 1631371.8114726979},
      {TCO::LAMBDA_YB6,            1,      1,    1.7,    1.2,    0.8,      1,      1, 1693938.8491511361},
   };

   const auto eps = [] (TCO order) {
      switch (order) {
      case TCO::LAMBDA_YB4_G32: return 1e-5;
      case TCO::LAMBDA_YB6: return 3e-5;
      default: break;
      }
      return 1e-7;
   };

   for (const auto& d: data) {
      INFO("order = " << static_cast<int>(d.order) << ", (mQ3,mD3,m3,mL3,mE3,mu,mA)/MS = ("
           << d.mQ3 << "," << d.mD3 << "," << d.m3 << "," << d.mL3 << "," << d.mE3 << ","
           << d.mu << "," << d.mA << ")");

      const double MS = 1000;
      const double tb = 10;
      const double beta = std::atan(tb);
      const double v = 245.;
      Parameters p;
      p.scale = MS;
      p.mu    = d.mu*MS;
      p.g1    = 0.448494;
      p.g2    = 0.607902;
      p.g3    = 1.05733;
      p.vu    = v*std::sin(beta);
      p.vd    = v*std::cos(beta);
      p.mq2   = std::pow(d.mQ3*MS, 2)*RM33::Identity();
      p.mu2   = 2.1*MS*MS*RM33::Identity();
      p.md2   = std::pow(d.mD3*MS, 2)*RM33::Identity();
      p.ml2   = std::pow(d.mL3*MS, 2)*RM33::Identity();
      p.me2   = std::pow(d.mE3*MS, 2)*RM33::Identity();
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
      p.MG    = d.m3*MS;
      p.MA    = d.mA*MS;
      p.validate(false);

      CHECK_CLOSE(threshold(p, d.order), d.expected, eps(d.order));
   }
}


TEST_CASE("test_at_as_threshold_corrections_near_degenerate_masses")
{
   // The O(at*as^n) threshold corrections and the DR' -> MS-bar shift
   // of the 3-loop correction to lambda at points close to degenerate
   // masses (within the 1% windows, where the limits for degenerate
   // masses were used before), compared to the expressions for
   // general masses, evaluated with 250 digits.
   using TCO = ThresholdCouplingOrders;

   const TCO orders[] = {
      TCO::YT_AS, TCO::YT_AS2, TCO::LAMBDA_AT, TCO::LAMBDA_AT_AS, TCO::LAMBDA_AT_AS2, TCO::VEV_YT2
   };

   // masses in units of MS, msq = soft mass of the 1st/2nd generation squarks
   const struct {
      double mQ3, mU3, m3, msq, xt;
      double expected[7]; // orders[] and getDRbarPrimeToMSbarShift(3,1,1)
   } data[] = {
      {1  , 1.006, 1.6  , 1.3, 2    , {-1.100129251405954, 11.546716312529668, 31.97573000167872, 71.408745410635603, 1129.6733250912987, 0.99402511384024095, -4672.2650118838956}},
      {1.4, 1    , 1.009, 1.3, -2.45, {4.2171335196848903, 81.713546949205096, 36.957368033069976, 56.840710336198526, 9275.0374881753414, 1.0362880566917996, -13081.213928373612}},
      {1  , 1.4  , 0.995, 1.3, 2    , {-0.42058979981311784, 20.083118308608896, 29.881544060866155, -45.286947352737357, 2423.1859279772907, 0.69057096655846706, -4736.6662531125003}},
      {1  , 1.009, 0.991, 1.5, 2    , {-1.3093153647904723, 7.4661614547233901, 31.963396510322127, 40.186343838239225, 234.19233921570006, 0.99105640961509245, -4460.9777889305669}},
      {1  , 1.009, 0.991, 1  , 2    , {-1.3093153647904723, 8.0462762673038153, 31.963396510322127, 40.186343838239225, 55.854231807313091, 0.99105640961509245, -4169.8286778078127}},
      {1  , 1.002, 0.998, 1  , -2.45, {4.5934675551991502, 76.531688115814092, 36.0238956168428, 95.801156487290612, 5757.3478435089619, 1.4976279469524563, -21165.886519421412}},
      {1  , 1    , 1    , 1  , 2    , {-1.3333333466666666, 8.0555554025925939, 32.000000020000002, 42.666668266666662, 21.333345670484672, 1.000000005, -4220.4444317555553}},
   };

   for (const auto& d: data) {
      const double MS = 2000;
      const double tb = 10;
      const double beta = std::atan(tb);
      const double v = 246.;
      Parameters p;
      p.scale = MS;
      p.mu    = MS;
      p.g1    = 0.46;
      p.g2    = 0.64;
      p.g3    = 1.0;
      p.vu    = v*std::sin(beta);
      p.vd    = v*std::cos(beta);
      p.mq2   = std::pow(d.msq*MS, 2)*RM33::Identity();
      p.md2   = p.mq2;
      p.mu2   = p.mq2;
      p.mq2(2,2) = std::pow(d.mQ3*MS, 2);
      p.mu2(2,2) = std::pow(d.mU3*MS, 2);
      p.ml2   = MS*MS*RM33::Identity();
      p.me2   = p.ml2;
      p.Au.setZero();
      p.Ad.setZero();
      p.Ae.setZero();
      p.Au(2,2) = d.xt*MS + p.mu/tb;
      p.Yu.setZero();
      p.Yd.setZero();
      p.Ye.setZero();
      p.Yu(2,2) = 0.85;
      p.Yd(2,2) = 0.1;
      p.Ye(2,2) = 0.05;
      p.M1    = MS;
      p.M2    = MS;
      p.MG    = d.m3*MS;
      p.MA    = MS;
      p.validate(false);

      const ThresholdCalculator tc(p, false);

      for (int i = 0; i < 6; ++i) {
         INFO("order = " << static_cast<int>(orders[i]) << ", (mQ3,mU3,m3,msq)/MS = ("
              << d.mQ3 << "," << d.mU3 << "," << d.m3 << "," << d.msq << "), Xt/MS = " << d.xt);
         CHECK_CLOSE(tc.getThresholdCorrection(orders[i], RenSchemes::DRBARPRIME, 1), d.expected[i], 1e-5);
      }

      INFO("DR' -> MS-bar shift, (mQ3,mU3,m3,msq)/MS = ("
           << d.mQ3 << "," << d.mU3 << "," << d.m3 << "," << d.msq << "), Xt/MS = " << d.xt);
      CHECK_CLOSE(tc.getDRbarPrimeToMSbarShift(3, 1, 1), d.expected[6], 1e-5);
   }
}
