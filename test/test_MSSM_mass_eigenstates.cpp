#include "doctest.h"
#include "himalaya/mh2_fo/MSSM_mass_eigenstates.hpp"
#include <cmath>
#include <stdexcept>
#include <tuple>

#define CHECK_CLOSE(a,b,eps) CHECK((a) == doctest::Approx(b).epsilon(eps))

using namespace himalaya;
using namespace himalaya::mh2_fo;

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

/// returns tree-level, 1-loop and 2-loop contributions to Mh^2
std::tuple<double,double,double> calc_Mh2(const Parameters& p, bool only_at = false)
{
   return MSSM_mass_eigenstates(p, only_at).calculate_Mh2();
}

} // anonymous namespace

/// The O(at) 1-loop contribution must not depend on yb and ytau.
TEST_CASE("test_only_at_independent_of_yb_ytau")
{
   for (double tb: {5., 20., 50.}) {
      INFO("tan(beta) = " << tb);

      const auto with_yb   = calc_Mh2(make_point(3000, tb, 0.8, 0.5, 0.5), true);
      const auto without_yb = calc_Mh2(make_point(3000, tb, 0.8, 0., 0.), true);

      CHECK_CLOSE(std::get<1>(with_yb), std::get<1>(without_yb), 1e-6);

      // the full 1-loop contribution does depend on yb and ytau
      const auto full_with_yb   = calc_Mh2(make_point(3000, tb, 0.8, 0.5, 0.5));
      const auto full_without_yb = calc_Mh2(make_point(3000, tb, 0.8, 0., 0.));

      CHECK(std::abs(std::get<1>(full_with_yb)/std::get<1>(full_without_yb) - 1) > 1e-3);
   }
}

/// The 2-loop contribution must be finite and continuous in the limit
/// of vanishing bottom/tau Yukawa coupling, in particular the O(at^2)
/// contribution must not be dropped for yb = 0.
TEST_CASE("test_2loop_small_yb_ytau")
{
   for (double MS: {500., 3000., 30000.}) {
      for (double tb: {3., 20., 50.}) {
         const auto ref = std::get<2>(calc_Mh2(make_point(MS, tb, 0.8, 1e-4, 1e-4)));

         for (double y: {1e-6, 1e-8, 1e-10, 1e-14, 0.}) {
            INFO("MS = " << MS << ", tan(beta) = " << tb << ", yb = ytau = " << y);
            const auto val = std::get<2>(calc_Mh2(make_point(MS, tb, 0.8, y, y)));
            CHECK(std::isfinite(val));
            CHECK_CLOSE(val, ref, 1e-5);
         }
      }
   }
}

/// yb = 0 with degenerate sbottom soft-breaking masses leads to a
/// sbottom mixing angle of pi/2.  The 2-loop contribution must be
/// finite and continuous.
TEST_CASE("test_2loop_yb_0_degenerate_sbottoms")
{
   for (double tb: {3., 20., 50.}) {
      auto p_ref = make_point(5000, tb, 0.8, 1e-4, 0.1);
      auto p_0   = make_point(5000, tb, 0.8, 0., 0.1);

      for (auto p: {&p_ref, &p_0}) {
         p->md2 = p->mq2;
         p->MSb.setConstant(NaN);
         p->s2b = NaN;
         p->theta_b = NaN;
         p->validate(false);
      }

      INFO("tan(beta) = " << tb << ", theta_b = " << p_0.theta_b);

      const auto ref = std::get<2>(calc_Mh2(p_ref));
      const auto val = std::get<2>(calc_Mh2(p_0));

      CHECK(std::isfinite(val));
      CHECK_CLOSE(val, ref, 1e-5);
   }
}

/// Xt = 0 with mU3 < mQ3 leads to a stop mixing angle of pi/2.  The
/// 2-loop contribution must be finite and continuous.
TEST_CASE("test_2loop_Xt_0")
{
   for (double tb: {3., 20., 50.}) {
      double res[3] = {};
      int i = 0;

      for (double xt: {-1e-6, 0., 1e-6}) {
         auto p = make_point(3000, tb, 0.85, 0.15, 0.1);
         p.mu2 = 0.8*p.mq2;
         p.Au(2,2) = xt*p.scale + p.mu/tb;
         p.MSt.setConstant(NaN);
         p.s2t = NaN;
         p.theta_t = NaN;
         p.validate(false);
         res[i++] = std::get<2>(calc_Mh2(p));
      }

      INFO("tan(beta) = " << tb);
      CHECK(std::isfinite(res[1]));
      CHECK_CLOSE(res[1], res[0], 1e-5);
      CHECK_CLOSE(res[1], res[2], 1e-5);
   }
}

/// The 2-loop contribution must be finite and continuous in the limit
/// of vanishing top Yukawa coupling.
TEST_CASE("test_2loop_small_yt")
{
   for (double MS: {500., 3000., 30000.}) {
      for (double tb: {3., 20., 50.}) {
         const auto ref = std::get<2>(calc_Mh2(make_point(MS, tb, 1e-4, 0.3, 0.1)));

         for (double y: {1e-6, 1e-8, 1e-10, 0.}) {
            INFO("MS = " << MS << ", tan(beta) = " << tb << ", yt = " << y);
            const auto val = std::get<2>(calc_Mh2(make_point(MS, tb, y, 0.3, 0.1)));
            CHECK(std::isfinite(val));
            CHECK_CLOSE(val, ref, 1e-5);
         }
      }
   }
}

TEST_CASE("test_set_correction_invalid")
{
   mh2_fo::MSSM_mass_eigenstates me(make_point(2000, 10, 0.8, 0.3, 0.1));

   CHECK_NOTHROW(me.set_correction(CouplingOrders::YT6, 0));
   CHECK_NOTHROW(me.set_correction(CouplingOrders::YT6, 1));
   CHECK_THROWS_AS(me.set_correction(CouplingOrders::YT6, 2), std::invalid_argument);
   CHECK_THROWS_AS(me.set_correction(CouplingOrders::YT6, -1), std::invalid_argument);
}

// This test ensures that the fixed-order calculation validates its
// input and that it yields the same result if only the sfermion masses
// and sin(2 theta) are given, also if cos(2 theta) < 0 (mQ3 > mU3).
TEST_CASE("test_unvalidated_input_with_s2t")
{
   const double MS = 2000., tb = 10.;

   // unvalidated point with mQ3 > mU3
   auto make = [&] {
      auto p = make_point(MS, tb, 0.86, 0.13, 0.1);
      p.MW = p.MZ = p.Mt = p.Mb = p.Mtau = NaN;
      p.MSt.setConstant(NaN);
      p.MSb.setConstant(NaN);
      p.MStau.setConstant(NaN);
      p.s2t = p.s2b = p.s2tau = NaN;
      p.theta_t = p.theta_b = p.theta_tau = NaN;
      p.mq2(2,2) = 2*MS*MS;
      return p;
   };

   auto full = make();
   full.validate(false);

   REQUIRE(std::cos(2*full.theta_t) < -0.1);

   // only masses and sin(2 theta) given, not validated
   auto pars = make();
   pars.MSt = full.MSt;
   pars.MSb = full.MSb;
   pars.MStau = full.MStau;
   pars.s2t = full.s2t;
   pars.s2b = full.s2b;
   pars.s2tau = full.s2tau;

   const auto mh2_full = calc_Mh2(full);
   const auto mh2_pars = calc_Mh2(pars);

   CHECK_CLOSE(std::get<0>(mh2_pars), std::get<0>(mh2_full), 1e-10);
   CHECK_CLOSE(std::get<1>(mh2_pars), std::get<1>(mh2_full), 1e-10);
   CHECK_CLOSE(std::get<2>(mh2_pars), std::get<2>(mh2_full), 1e-10);
}
