#include "doctest.h"
#include "himalaya/mh2_eft/Mh2EFTCalculator.hpp"
#include <cmath>
#include <stdexcept>

#define CHECK_CLOSE(a,b,eps) CHECK((a) == doctest::Approx(b).epsilon(eps))

using namespace himalaya;
using namespace himalaya::mh2_eft;

namespace {

/// parameter point with non-degenerate sfermions and given Yukawas
Parameters make_point(double MS, double tb, double yt, double yb, double ytau)
{
   const double beta = std::atan(tb);
   const double v = 245.;
   const double m2 = MS*MS;

   Parameters p;
   p.scale = MS;
   p.mu    = MS;
   p.g1    = 0.448494;
   p.g2    = 0.607902;
   p.g3    = 1.05733;
   p.vu    = v*std::sin(beta);
   p.vd    = v*std::cos(beta);
   p.mq2   = m2*RM33::Identity();
   p.md2   = 1.5*m2*RM33::Identity();
   p.mu2   = 1.2*m2*RM33::Identity();
   p.ml2   = m2*RM33::Identity();
   p.me2   = 1.5*m2*RM33::Identity();
   p.Au.setZero();
   p.Ad.setZero();
   p.Ae.setZero();
   p.Au(2,2) = 1.5*MS + p.mu/tb;
   p.Ad(2,2) = -MS;
   p.Ae(2,2) = -MS;
   p.Yu.setZero();
   p.Yd.setZero();
   p.Ye.setZero();
   p.Yu(2,2) = yt;
   p.Yd(2,2) = yb;
   p.Ye(2,2) = ytau;
   p.M1    = MS;
   p.M2    = MS;
   p.MG    = MS;
   p.MA    = MS;
   p.validate(false);

   return p;
}

} // anonymous namespace

/// The default 2-loop EFT correction is O(at*as + at^2), which does
/// not depend on yb.  In particular, O(at^2) must not be dropped for
/// yb = 0.
TEST_CASE("test_2loop_yb_0")
{
   const double tb = 20;

   const auto p0 = make_point(5000, tb, 0.8, 0.0 , 0.1);
   const auto p1 = make_point(5000, tb, 0.8, 1e-3, 0.1);

   const double dmh2_0 = Mh2EFTCalculator(p0, false).getDeltaMh2EFT2Loop(1, 1);
   const double dmh2_1 = Mh2EFTCalculator(p1, false).getDeltaMh2EFT2Loop(1, 1);

   CHECK(std::isfinite(dmh2_0));
   CHECK_CLOSE(dmh2_0, dmh2_1, 1e-10);

   // O(at^2) contribution is non-zero
   Mh2EFTCalculator mhc(p0, false);
   const double dmh2_all = mhc.getDeltaMh2EFT2Loop(1, 1);
   mhc.setCorrectionFlag(CouplingOrders::YT6, 0);
   const double dmh2_no_yt6 = mhc.getDeltaMh2EFT2Loop(1, 1);
   CHECK(std::abs(dmh2_all - dmh2_no_yt6) > 1e-3*std::abs(dmh2_all));
}

/// 2-loop EFT correction with all Yukawa corrections enabled at mu =
/// mQ3, where the threshold corrections for general masses are of
/// the form 0/0
TEST_CASE("test_2loop_mu_eq_mQ3")
{
   const auto calc_dmh2 = [] (double mu) {
      auto p = make_point(2000, 10, 0.8, 0.3, 0.1);
      p.mu = mu;
      p.validate(false);
      Mh2EFTCalculator mhc(p, false);
      for (const auto o: {CouplingOrders::G32YB4, CouplingOrders::YB6, CouplingOrders::YT6,
                          CouplingOrders::YTAU2YB4, CouplingOrders::YT2YB4, CouplingOrders::YB2YT4,
                          CouplingOrders::YTAU4YB2, CouplingOrders::YTAU6}) {
         mhc.setCorrectionFlag(o, 1);
      }
      return mhc.getDeltaMh2EFT2Loop(1, 1);
   };

   const double mQ3 = 2000;
   const double dmh2 = calc_dmh2(mQ3);

   CHECK(std::isfinite(dmh2));
   CHECK_CLOSE(dmh2, calc_dmh2(mQ3*(1 + 1e-6)), 1e-4);
}

/// The 2-loop EFT correction of O((at + ab)^2) is invariant under
/// (mu, At, Ab) -> -(mu, At, Ab).  (The O(at*as) correction is not,
/// because the gluino mass is not flipped.)
TEST_CASE("test_2loop_mu_sign_symmetry")
{
   const auto calc_dmh2 = [] (double sgn) {
      auto p = make_point(2000, 20, 0.8, 0.3, 0.1);
      p.mu *= sgn;
      p.Au *= sgn;
      p.Ad *= sgn;
      p.Ae *= sgn;
      p.validate(false);
      Mh2EFTCalculator mhc(p, false);
      for (const auto o: {CouplingOrders::YB6, CouplingOrders::YT6, CouplingOrders::YT2YB4,
                          CouplingOrders::YB2YT4, CouplingOrders::YTAU6}) {
         mhc.setCorrectionFlag(o, 1);
      }
      mhc.setCorrectionFlag(CouplingOrders::G32YT4, 0);
      return mhc.getDeltaMh2EFT2Loop(1, 1);
   };

   CHECK_CLOSE(calc_dmh2(1), calc_dmh2(-1), 1e-10);
}

TEST_CASE("test_set_correction_flag_invalid")
{
   Mh2EFTCalculator mhc(make_point(2000, 10, 0.8, 0.3, 0.1), false);

   CHECK_NOTHROW(mhc.setCorrectionFlag(CouplingOrders::YT6, 0));
   CHECK_NOTHROW(mhc.setCorrectionFlag(CouplingOrders::YT6, 1));
   CHECK_THROWS_AS(mhc.setCorrectionFlag(CouplingOrders::YT6, 2), std::invalid_argument);
   CHECK_THROWS_AS(mhc.setCorrectionFlag(CouplingOrders::YT6, -1), std::invalid_argument);
}

/// For Mt = 0 all O(at*...) corrections vanish.
TEST_CASE("test_Mt_0")
{
   const auto p = make_point(2000, 10, 0, 0.3, 0.1);
   REQUIRE(p.Mt == 0);

   const Mh2EFTCalculator mhc(p, false);

   for (const int omitSMLogs: {0, 1}) {
      for (const int omitMSSMLogs: {0, 1}) {
         INFO("omitSMLogs = " << omitSMLogs << ", omitMSSMLogs = " << omitMSSMLogs);
         CHECK(mhc.getDeltaMh2EFT1Loop(omitSMLogs, omitMSSMLogs) == 0);
         CHECK(mhc.getDeltaMh2EFT2Loop(omitSMLogs, omitMSSMLogs) == 0);
         CHECK(mhc.getDeltaMh2EFT3Loop(omitSMLogs, omitMSSMLogs) == 0);
         CHECK(mhc.getDeltaMh2EFT3Loop(omitSMLogs, omitMSSMLogs, 0) == 0);
      }
   }
}
