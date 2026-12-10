#include "doctest.h"

#include "himalaya/HierarchyCalculator.hpp"
#include "himalaya/hierarchies/HierarchyFlags.hpp"

#include "himalaya/mh2_eft/EFTFlags.hpp"
#include "himalaya/mh2_eft/Mh2EFTCalculator.hpp"
#include "himalaya/mh2_eft/ThresholdCalculator.hpp"
#include "himalaya/misc/CouplingOrders.hpp"

#include <cmath>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>

#define CHECK_CLOSE(a,b,eps) CHECK((a) == doctest::Approx(b).epsilon(eps))

namespace {

double pow2(double x) { return x*x; }

himalaya::Parameters make_point(double MS = 100000., double tb = 5., double xt = 2.)
{
   const double beta = std::atan(tb);
   const double v = 245.;

   const double msq = MS;
   const double msu = MS;
   const double mg  = MS;
   const double msl = MS;
   const double mse = MS;

   const double Xt = xt * std::sqrt(msq * msu);

   himalaya::Parameters pars;
   pars.scale = MS;
   pars.mu    = MS;
   pars.g1    = 0.448494;
   pars.g2    = 0.607902;
   pars.g3    = 1.05733;
   pars.vu    = v*std::sin(beta);
   pars.vd    = v*std::cos(beta);
   pars.mq2   << pow2(msq), 0, 0, 0, pow2(msq), 0, 0, 0, pow2(msq);
   pars.md2   << pow2(MS) , 0, 0, 0, pow2(MS) , 0, 0, 0, pow2(MS);
   pars.mu2   << pow2(msu), 0, 0, 0, pow2(msu), 0, 0, 0, pow2(msu);
   pars.ml2   << pow2(msl), 0, 0, 0, pow2(msl), 0, 0, 0, pow2(msl);
   pars.me2   << pow2(mse), 0, 0, 0, pow2(mse), 0, 0, 0, pow2(mse);
   pars.Au    << 0, 0, 0, 0, 0, 0, 0, 0, Xt + pars.mu/tb;
   pars.Ae    << 0, 0, 0, 0, 0, 0, 0, 0, 0;
   pars.Ad    << 0, 0, 0, 0 ,0 ,0 ,0 ,0 ,0;
   pars.M1    = MS;
   pars.M2    = MS;
   pars.MG    = mg;
   pars.MW    = 74.597;
   pars.MZ    = 85.7704;
   pars.Mt    = 144.337;
   pars.Mb    = 2.37054;
   pars.Mtau  = 1.2;
   pars.MA    = MS;

   pars.validate(false);

   return pars;
}

// point with small Xt, because of missing higher order Xt terms in H3m
himalaya::Parameters make_degenerate_point(double eps = 0.)
{
   // MS = 1 TeV, Xt = 0.1 MS, TB = 5
   himalaya::Parameters pars;
   pars.scale = 1000;
   pars.mu    = 1000;
   pars.g3    = 1.05733;
   pars.vd    = 45.8309;
   pars.vu    = 229.155;
   pars.mq2   << 1e+06, 0, 0, 0, 1e+06, 0, 0, 0, 1e+06*(1 + eps);
   pars.md2   << 1e+06, 0, 0, 0, 1e+06, 0, 0, 0, 1e+06;
   pars.mu2   << 1e+06, 0, 0, 0, 1e+06, 0, 0, 0, 1e+06*(1 - eps);
   pars.Au    << 0, 0, 0, 0, 0, 0, 0, 0, 300;
   pars.Ad    << 0, 0, 0, 0, 0, 0, 0, 0, 5000;
   pars.MG    = 1000*(1 - eps);
   pars.MW    = 74.597;
   pars.MZ    = 85.7704;
   pars.Mt    = 144.337;
   pars.Mb    = 2.37054;
   pars.MA    = 1000;

   return pars;
}

/// calculates lightest mass eigenvalue of given mass matrix
double calc_Mh2(const Eigen::Matrix2d& Mh_mat)
{
   const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> es(Mh_mat);
   return es.eigenvalues()(0);
}

/// calculates Mh^2 in the EFT at tree level
double calc_Mh2_EFT_0L(const himalaya::Parameters& pars)
{
   const double beta = std::atan(pars.vu/pars.vd);
   const double cos_2beta = std::cos(2*beta);

   return pow2(pars.MZ * cos_2beta);
}

/// calculates Mh^2 in the EFT at 1-loop level
double calc_Mh2_EFT_1L(const himalaya::Parameters& pars)
{
   using namespace himalaya;
   using namespace himalaya::mh2_eft;

   himalaya::mh2_eft::Mh2EFTCalculator mhc(pars);
   mhc.setCorrectionFlag(CouplingOrders::G12G22, 0);
   mhc.setCorrectionFlag(CouplingOrders::G12YB2, 0);
   mhc.setCorrectionFlag(CouplingOrders::G14, 0);
   mhc.setCorrectionFlag(CouplingOrders::G24, 0);
   mhc.setCorrectionFlag(CouplingOrders::G12YB2, 0);
   mhc.setCorrectionFlag(CouplingOrders::G22YB2, 0);
   mhc.setCorrectionFlag(CouplingOrders::YB4, 0);
   mhc.setCorrectionFlag(CouplingOrders::G12YTAU2, 0);
   mhc.setCorrectionFlag(CouplingOrders::G22YTAU2, 0);
   mhc.setCorrectionFlag(CouplingOrders::YTAU4, 0);
   mhc.setCorrectionFlag(CouplingOrders::G12YT2, 0);
   mhc.setCorrectionFlag(CouplingOrders::G22YT2, 0);

   return mhc.getDeltaMh2EFT1Loop(1,1);
}

/// calculates Mh^2 in the EFT at 2-loop level
double calc_Mh2_EFT_2L(const himalaya::Parameters& pars)
{
   using namespace himalaya;
   using namespace himalaya::mh2_eft;

   himalaya::mh2_eft::Mh2EFTCalculator mhc(pars);
   mhc.setCorrectionFlag(CouplingOrders::G32YB4, 0);
   mhc.setCorrectionFlag(CouplingOrders::YB6, 0);
   mhc.setCorrectionFlag(CouplingOrders::YT6, 0);
   mhc.setCorrectionFlag(CouplingOrders::YTAU2YB4, 0);
   mhc.setCorrectionFlag(CouplingOrders::YTAU6, 0);
   mhc.setCorrectionFlag(CouplingOrders::YT2YB4, 0);
   mhc.setCorrectionFlag(CouplingOrders::YB2YT4, 0);

   return mhc.getDeltaMh2EFT2Loop(1,1);
}

/// calculates Mh^2 in the EFT at 3-loop level
/// zeta_switch == 0: all logs (SM + MSSM) + zeta w/o any logs
/// zeta_switch == 1: SM logs + zeta w/ MSSM logs from H3m
/// zeta_switch == 2: SM logs + zeta w/ MSSM logs from EFT
double calc_Mh2_EFT_3L(const himalaya::Parameters& pars, int zeta_switch)
{
   auto hc = himalaya::HierarchyCalculator(pars);
   const auto ho = hc.calculateDMh3L(false);

   const double zeta_3L_const    = ho.getDLambdaNonLog();
   const double zeta_3L_eft      = ho.getDLambdaEFT();
   const double zeta_3L_himalaya = ho.getDLambdaH3m();
   const double v2 = pow2(pars.vu) + pow2(pars.vd);

   himalaya::mh2_eft::Mh2EFTCalculator mhc(pars);

   // calculate only logs
   const double DMh2_EFT_3L_logs_SM =
      mhc.getDeltaMh2EFT3Loop(1,0,1) - mhc.getDeltaMh2EFT3Loop(0,0,1);
   const double DMh2_EFT_3L_logs_all =
      mhc.getDeltaMh2EFT3Loop(1,1,1) - mhc.getDeltaMh2EFT3Loop(0,0,1);
   const double DMh2_EFT_3L_logs_mixed =
      + mhc.getDeltaMh2EFT3Loop(1,1,1) // all logs + const
      - mhc.getDeltaMh2EFT3Loop(1,0,1) // subtract SM logs + const
      - mhc.getDeltaMh2EFT3Loop(0,1,1) // subtract MSSM logs + const
      + mhc.getDeltaMh2EFT3Loop(0,0,1); // add constant

   double DMh2_3L = 0.;

   switch (zeta_switch) {
   case 0: DMh2_3L = DMh2_EFT_3L_logs_all + zeta_3L_const*v2;
      break;
   case 1: DMh2_3L = DMh2_EFT_3L_logs_SM + DMh2_EFT_3L_logs_mixed + zeta_3L_himalaya*v2;
      break;
   case 2: DMh2_3L = DMh2_EFT_3L_logs_SM + DMh2_EFT_3L_logs_mixed + zeta_3L_eft*v2;
      break;
   default: INFO("Error: unknow switch value : " << zeta_switch);
   }

   return DMh2_3L;
}

} // anonymous namespace

TEST_CASE("test_delta_lambda")
{
   using namespace himalaya;

   const auto pars = make_point();
   auto hc = HierarchyCalculator(pars);
   const auto ho = hc.calculateDMh3L(false);

   const auto DMh_0L = ho.getDMh(0);
   const auto DMh_1L = ho.getDMh(1);
   const auto DMh_2L = ho.getDMh(2);
   const auto DMh_3L = ho.getDMh(3);

   const auto Mh2_0L = calc_Mh2(DMh_0L);
   const auto Mh2_1L = calc_Mh2(DMh_0L + DMh_1L);
   const auto Mh2_2L = calc_Mh2(DMh_0L + DMh_1L + DMh_2L);
   const auto Mh2_3L = calc_Mh2(DMh_0L + DMh_1L + DMh_2L + DMh_3L);

   // 3L expansion uncertainty
   const double Mh2_3L_uncert = ho.getDMhExpUncertainty(3);
   const double Mh2_3L_uncert_rel = Mh2_3L_uncert / Mh2_3L;

   const double Mh_0L = std::sqrt(Mh2_0L);
   const double Mh_1L = std::sqrt(Mh2_1L);
   const double Mh_2L = std::sqrt(Mh2_2L);
   const double Mh_3L = std::sqrt(Mh2_3L);
   const double Mh_3L_uncert_percent = Mh2_3L_uncert_rel*100;

   INFO("Mh(0L) = " << Mh_0L << " GeV");
   INFO("Mh(1L) = " << Mh_1L << " GeV");
   INFO("Mh(2L) = " << Mh_2L << " GeV");
   INFO("Mh(3L) = (" << Mh_3L << " +- " << Mh2_3L_uncert << ") GeV"
        << " (" << Mh_3L_uncert_percent << "%)");

   CHECK_CLOSE(Mh2_0L, calc_Mh2_EFT_0L(pars), 1e-5);

   CHECK_CLOSE(Mh2_1L, calc_Mh2_EFT_0L(pars)
                     + calc_Mh2_EFT_1L(pars), 1e-6);

   CHECK_CLOSE(Mh2_2L, calc_Mh2_EFT_0L(pars)
                     + calc_Mh2_EFT_1L(pars)
                     + calc_Mh2_EFT_2L(pars), 1e-5);

   CHECK_CLOSE(Mh2_3L, calc_Mh2_EFT_0L(pars)
                     + calc_Mh2_EFT_1L(pars)
                     + calc_Mh2_EFT_2L(pars)
                     + calc_Mh2_EFT_3L(pars, 0), 1e-4);

   CHECK_CLOSE(Mh2_3L, calc_Mh2_EFT_0L(pars)
                     + calc_Mh2_EFT_1L(pars)
                     + calc_Mh2_EFT_2L(pars)
                     + calc_Mh2_EFT_3L(pars, 1), 1e-4);

   CHECK_CLOSE(Mh2_3L, calc_Mh2_EFT_0L(pars)
                     + calc_Mh2_EFT_1L(pars)
                     + calc_Mh2_EFT_2L(pars)
                     + calc_Mh2_EFT_3L(pars, 2), 1e-4);
}

TEST_CASE("test_lambda_limit_degenerate")
{
   using namespace himalaya;

   const auto pars = make_degenerate_point(0.03);
   auto hc = HierarchyCalculator(pars);
   const auto ho = hc.calculateDMh3L(false);

   const auto z2_gen_Himalaya = ho.getDLambdaH3m();
   const auto z2_gen_EFT      = ho.getDLambdaEFT();
   const auto uncertainty     = ho.getDLambdaUncertainty(3);

   INFO("uncertainty: " << uncertainty);

   CHECK_CLOSE(z2_gen_Himalaya, z2_gen_EFT, uncertainty);
}

/// Compare analytic expressions Eqs.(43)-(44) from arXiv:1807.03509
/// with Himalaya calculation.
TEST_CASE("test_lambda_degenerate")
{
   using namespace himalaya;

   const auto MS = 5000.;
   const auto tb = 20.;
   const auto xt = -2.;
   const auto pars = make_point(MS, tb, xt);

   const double PI = 3.141592653589793;
   const double z3 = 1.202056903159594; // Zeta[3]
   const double k = 0.006332573977646111; // 1/(4Pi)^2
   const double sqrt2 = 1.414213562373095; // Sqrt[2]
   const double Q = pars.scale;
   const double Q2 = pow2(Q);
   const double MS2 = pow2(MS);
   const double LS = std::log(Q2/MS2);
   const double LS2 = pow2(LS);
   const double LS3 = LS2*LS;
   const double xt2 = pow2(xt);
   const double xt3 = xt2*xt;
   const double yt = sqrt2*pars.Mt/pars.vu;
   const double g3 = pars.g3;
   const double alt = pow2(yt)/(4.*PI); // Eq.(7) from arXiv:1807.03509
   const double alt2 = pow2(alt);
   const double as = pow2(g3)*k; // Eq.(7) from arXiv:1807.03509
   const double as2 = pow2(as);
   const double sb = std::sin(std::atan(tb)); // sin(beta)
   const double sb4 = pow2(pow2(sb)); // sin^4(beta)

   auto hc = HierarchyCalculator(pars);
   const auto ho = hc.calculateDMh3L(false);

   // Delta lambda calculated with Himalaya
   const auto dl3 = ho.getDLambda(3);
   // delta lambda calculated with Himalaya (shift DR' -> MS)
   const auto dl3_shift = ho.getDLambdaDRbarPrimeToMSbarShift(3);

   /*
     Eq.(11) from arXiv:1807.03509

     cSM20 = (-1888/9 + 160 Zeta[3] + 7424/45 Zeta[2]^2 - 1024/3 PolyLog[4,1/2] - 512/9 PolyLog[2,1/2]^2 - 1024/9 PolyLog[2,1/2] Zeta[2])
   */

   const double cSM20 = 124.0607590216004;

   // Eq.(43) from arXiv:1807.03509
   const double dl3_analytic = alt2*as2*sb4*(
      1./27. * (
                6082 - 27832*LS + 14856*LS2 - 4032*LS3
                - 15408*z3 + 1728*LS*z3 - 27*cSM20
                + xt*(7616*LS - 11712*LS2 + 32*(-940 + 477*z3))
                + xt2*(28848 - 2640*LS + 1008*LS2 - 11880*z3)
                + xt3*(160*LS + 864*LS2 + 8*(2722 - 2259*z3))
                )
      );

   // Eq.(44) from arXiv:1807.03509
   const double dl3_analytic_shift = alt2*as2*sb4*(
      1./27. * (
                26916*LS - 18816*LS2 - 5904*LS3
                - xt*(-3744 + 14016*LS + 18816*LS2)
                - xt2*(29652 - 5424*LS - 9936*LS2)
                - xt3*(-6768 - 13152*LS - 2688*LS2)
                )
      );

   const int hierarchy = ho.getSuitableHierarchy();
   const auto hierarchy_name = ho.getH3mHierarchyNotation(hierarchy);

   INFO("MS = " << MS << ", tb = " << tb << ", xt = " << xt);
   INFO("yt = " << yt << ", g3 = " << g3 << ", LS = " << LS);
   INFO("αt^2 = " << alt2 << ", as^2 = " << as2);
   INFO("hierarchy = " << hierarchy_name);

   const double eps = 1e-5;

   CHECK_CLOSE(dl3, dl3_analytic, eps);
   CHECK_CLOSE(dl3_shift, dl3_analytic_shift, eps);
}

/// ensure that unsupported 3-loop threshold correction Δλ of O(ab*as^2) are set to zero
TEST_CASE("test_delta_lambda_ab_as^2")
{
   using namespace himalaya;

   const auto pars = make_point();
   auto hc = HierarchyCalculator(pars);
   const auto ho = hc.calculateDMh3L(true);

   CHECK(ho.getDLambdaH3m() == 0);
   CHECK(ho.getDLambdaEFT() == 0);
   CHECK(ho.getDLambdaNonLog() == 0);
   CHECK(ho.getDLambdaUncertainty(3) == 0);
   CHECK(ho.getDLambda(3) == 0);
   CHECK(ho.getDLambdaDRbarPrimeToMSbarShift(3) == 0);
}


/// The DR' -> MS-bar shift of Delta lambda at O(at*as) equals the
/// difference of the MS-bar and DR' threshold corrections of
/// O(at*as).  (Before, the shift contained the 1-loop prefactor
/// twice.)
TEST_CASE("test_delta_lambda_2L_DRbarPrime_to_MSbar_shift")
{
   using namespace himalaya::mh2_eft;

   for (const double xt: {0., 2., -2.45}) {
      auto p = make_point(2000., 10., xt);
      himalaya::HierarchyCalculator hc(p, false);
      const auto ho = hc.calculateDMh3L(false);

      // threshold corrections at the stop masses, as in HierarchyCalculator
      p.validate(false);
      auto p_mass_ES = p;
      p_mass_ES.mu2(2,2) = pow2(p.MSt(0));
      p_mass_ES.mq2(2,2) = pow2(p.MSt(1));
      const ThresholdCalculator tc(p_mass_ES, false);

      const double v2 = pow2(p.vu) + pow2(p.vd);
      const double gt = std::sqrt(2.)*p.Mt/std::sqrt(v2);
      const double Pi = 3.1415926535897932384626433832795;
      const double pref_2L = pow2(1./pow2(4*Pi)) * pow2(p.Mt * gt * p.g3);
      const double lambda_2L_MS = pref_2L*tc.getThresholdCorrection(
         ThresholdCouplingOrders::LAMBDA_AT_AS, RenSchemes::TEST, 1)/v2;
      const double lambda_2L_DRp = pref_2L*tc.getThresholdCorrection(
         ThresholdCouplingOrders::LAMBDA_AT_AS, RenSchemes::DRBARPRIME, 1)/v2;

      INFO("Xt/MS = " << xt);
      CHECK_CLOSE(ho.getDLambda(2), lambda_2L_DRp, 1e-10);
      CHECK_CLOSE(ho.getDLambdaDRbarPrimeToMSbarShift(2), lambda_2L_MS - lambda_2L_DRp, 1e-10);
   }
}


/// The logarithmic terms of the 3-loop Delta lambda obtained from the
/// H3m expansions must agree with the exact EFT logarithms, at points
/// where the respective hierarchy is selected and close to its ideal
/// mass configuration.  Both Delta lambdas share the same
/// non-logarithmic part, so the difference of Delta lambda between two
/// renormalization scales tests the logarithmic terms only.  (h4 is
/// not covered, because it is not selected near its ideal mass
/// configuration.)
TEST_CASE("test_delta_lambda_H3m_logs")
{
   using namespace himalaya::hierarchies;

   const auto make = [] (double MS, double mQ3, double mU3, double mG,
                         double msq, double xt, double Q) {
      const double tb = 10, beta = std::atan(tb);
      himalaya::Parameters p;
      p.scale = Q*MS;
      p.mu = MS;
      p.g1 = 0.46;
      p.g2 = 0.65;
      p.g3 = 1.166;
      p.vd = 246*std::cos(beta);
      p.vu = 246*std::sin(beta);
      p.mq2 = pow2(msq*MS)*himalaya::RM33::Identity();
      p.md2 = p.mq2;
      p.mu2 = p.mq2;
      p.mq2(2,2) = pow2(mQ3*MS);
      p.mu2(2,2) = pow2(mU3*MS);
      p.ml2 = pow2(MS)*himalaya::RM33::Identity();
      p.me2 = p.ml2;
      p.Au(2,2) = xt*std::sqrt(mQ3*mU3)*MS + p.mu/tb;
      p.Yu(2,2) = 0.862;
      p.Yd(2,2) = 0.133;
      p.Ye(2,2) = 0.101;
      p.MA = MS;
      p.M1 = MS;
      p.M2 = MS;
      p.MG = mG*MS;
      return p;
   };

   // soft-breaking masses in units of MS
   const struct { int hierarchy; double MS, mQ3, mU3, mG, msq, eps; } data[] = {
      {Hierarchies::h3     , 3000, 1, 1.01, 1.08, 1.1 , 3e-3},
      {Hierarchies::h32q2g , 3000, 1, 1.01, 0.95, 1.0 , 3e-3},
      {Hierarchies::h3q22g , 3000, 1, 1.01, 0.97, 1.1 , 3e-3},
      {Hierarchies::h5     , 1000, 5, 1   , 1   , 25  , 3e-3},
      {Hierarchies::h5g1   , 1000, 5, 1   , 1.05, 25  , 3e-3},
      {Hierarchies::h6     , 1000, 5, 1   , 4.95, 15  , 3e-3},
      {Hierarchies::h6b    , 1000, 5, 1   , 4.95, 4.95, 3e-3},
      {Hierarchies::h6b2qg2, 1000, 5, 1   , 5.1 , 4.95, 3e-3},
      {Hierarchies::h6bq22g, 1000, 5, 1   , 4.95, 5.1 , 3e-3},
      {Hierarchies::h6bq2g2, 1000, 5, 1   , 5.1 , 5.1 , 3e-3},
      {Hierarchies::h6g2   , 1000, 5, 1   , 5.1 , 15  , 3e-3},
      {Hierarchies::h9     , 3000, 1, 1.05, 0.07, 1.0 , 3e-3},
      {Hierarchies::h9q2   , 3000, 1, 1.05, 0.07, 1.2 , 1e-2},
   };

   for (const auto& d: data) {
      for (const double xt: {0.2, -0.2}) {
         // Delta lambda at the renormalization scales Q = MS and Q = 0.3 MS
         const auto ho1 = himalaya::HierarchyCalculator(
            make(d.MS, d.mQ3, d.mU3, d.mG, d.msq, xt, 1.0), false).calculateDMh3L(false);
         const auto ho2 = himalaya::HierarchyCalculator(
            make(d.MS, d.mQ3, d.mU3, d.mG, d.msq, xt, 0.3), false).calculateDMh3L(false);

         INFO("hierarchy " << d.hierarchy << ", Xt/MS = " << xt);
         CHECK(ho1.getSuitableHierarchy() == d.hierarchy);
         CHECK(ho2.getSuitableHierarchy() == d.hierarchy);

         if (ho1.getSuitableHierarchy() != d.hierarchy ||
             ho2.getSuitableHierarchy() != d.hierarchy) {
            continue;
         }

         const double logsH3m = ho2.getDLambdaH3m() - ho1.getDLambdaH3m();
         const double logsEFT = ho2.getDLambdaEFT() - ho1.getDLambdaEFT();

         // relative comparison (doctest::Approx is absolute for |x| << 1)
         INFO("logs from H3m: " << logsH3m << ", from EFT: " << logsEFT);
         CHECK(std::abs(logsH3m - logsEFT) < d.eps*std::abs(logsEFT));
      }
   }
}
