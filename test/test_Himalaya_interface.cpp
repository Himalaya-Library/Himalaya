#include "doctest.h"

#include "himalaya/HierarchyCalculator.hpp"
#include "himalaya/Himalaya_interface.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#define CHECK_CLOSE(a,b,eps) CHECK((a) == doctest::Approx(b).epsilon(eps))

namespace {

himalaya::Parameters test_stop_mixing() {
   himalaya::Parameters pars;

   const double MS = 10000.;
   const double MS2 = MS*MS;
   const double Xt = -sqrt(6.)*MS;
   const double tb = 20.;

   pars.scale = MS;
   pars.mu = MS;
   pars.g3 = 1.10073;
   pars.vd = 246*std::cos(std::atan(tb));
   pars.vu = 246*std::sin(std::atan(tb));
   pars.mq2 << MS2, 0, 0,
               0, MS2, 0,
               0, 0, MS2;
   pars.md2 << MS2, 0, 0,
               0, MS2, 0,
               0, 0, MS2;
   pars.mu2 << MS2, 0, 0,
               0, MS2, 0,
               0, 0, 9.99995e+07;
   pars.Ad(2,2) = 0;
   pars.Au(2,2) = Xt + pars.mu/tb;
   pars.MA = MS;
   pars.MG = 4*MS;
   pars.MW = 78.9441;
   pars.MZ = 90.5119;
   pars.Mt = 154.682;
   pars.Mb = 2.50901;

   return pars;
}

himalaya::Parameters test_sfermion_ordering() {
   himalaya::Parameters pars;

   const double MS = 10000.;
   const double MS2 = MS*MS;
   const double Xt = -sqrt(6.)*MS;
   const double tb = 20.;

   pars.scale = MS;
   pars.mu = MS;
   pars.g3 = 1.10073;
   pars.vd = 246*std::cos(std::atan(tb));
   pars.vu = 246*std::sin(std::atan(tb));
   pars.mq2 << MS2, 0, 0,
               0, MS2, 0,
               0, 0, MS2;
   pars.md2 << MS2, 0, 0,
               0, MS2, 0,
               0, 0, MS2;
   pars.mu2 << MS2, 0, 0,
               0, MS2, 0,
               0, 0, 9.99995e+07;
   pars.Ad(2,2) = 0;
   pars.Au(2,2) = Xt + pars.mu/tb;
   pars.MA = MS;
   pars.MG = 4*MS;
   pars.MW = 78.9441;
   pars.MZ = 90.5119;
   pars.Mt = 154.682;
   pars.Mb = 2.50901;

   pars.MSt << 2*MS, MS;
   pars.MSb << 2*MS, MS;
   pars.MStau << 2*MS, MS;
   pars.s2t = -1;
   pars.s2b = -1;
   pars.s2tau = -1;

   return pars;
}

} // anonymous namespace

// This test ensures that for test_stop_mixing() point the sign of s2t
// is positive.  This must be the case, because mq2(2,2) < mu(2,2), so
// ~t1 = ~tL and ~t2 = ~tR.
TEST_CASE("test_stop_mixing")
{
   auto point = test_stop_mixing();
   point.validate(false);

   CHECK_CLOSE(point.s2t, 1., 0.001);
   CHECK(point.MSt(0) < point.MSt(1));
}

// This test ensures that the sfermion masses get properly ordered and
// the mixing angle theta and s2t are adapted properly.
TEST_CASE("test_sfermion_ordering")
{
   const double pi = 3.1415926535897932;

   auto point = test_sfermion_ordering();
   point.validate(false);

   CHECK(point.MSt(0) < point.MSt(1));
   CHECK(point.MSb(0) < point.MSb(1));
   CHECK(point.MStau(0) < point.MStau(1));

   CHECK_CLOSE(point.s2t, 1., 0.001);
   CHECK_CLOSE(point.s2b, 1., 0.001);
   CHECK_CLOSE(point.s2tau, 1., 0.001);

   CHECK_CLOSE(point.theta_t, pi/4, 0.001);
   CHECK_CLOSE(point.theta_b, pi/4, 0.001);
   CHECK_CLOSE(point.theta_tau, pi/4, 0.001);
}

// This test ensures that the 3rd generation Yukawa couplings are
// calculated from the given masses, if the Yukawa couplings are not
// given.  Otherwise, the fixed-order calculation (which uses the
// Yukawa couplings) would be performed with vanishing Yukawa
// couplings.
TEST_CASE("test_yukawas_from_masses")
{
   const double sqrt2 = std::sqrt(2.);

   SUBCASE("masses given, Yukawa couplings not given") {
      auto point = test_stop_mixing(); // sets Mt and Mb, but not Mtau
      point.validate(false);

      CHECK_CLOSE(point.Yu(2,2), sqrt2*point.Mt/point.vu, 1e-15);
      CHECK_CLOSE(point.Yd(2,2), sqrt2*point.Mb/point.vd, 1e-15);
      CHECK(point.Mtau == 0.);
      CHECK(point.Ye(2,2) == 0.);
   }

   SUBCASE("given Yukawa couplings are not overwritten") {
      auto point = test_stop_mixing();
      point.Yu(2,2) = 0.9;
      point.Yd(2,2) = 0.1;
      point.validate(false);

      CHECK(point.Yu(2,2) == 0.9);
      CHECK(point.Yd(2,2) == 0.1);
   }
}

namespace {

/// point with sizeable sfermion mixing and mQ3 > mU3, mQ3 > mD3, mL3 > mE3
himalaya::Parameters make_heavy_left_point()
{
   himalaya::Parameters pars;

   const double MS = 2000.;
   const double tb = 20.;

   pars.scale = MS;
   pars.mu = MS;
   pars.g1 = 0.46;
   pars.g2 = 0.65;
   pars.g3 = 1.1;
   pars.vd = 246*std::cos(std::atan(tb));
   pars.vu = 246*std::sin(std::atan(tb));
   pars.mq2 = MS*MS*himalaya::RM33::Identity();
   pars.md2 = pars.mq2;
   pars.mu2 = pars.mq2;
   pars.ml2 = pars.mq2;
   pars.me2 = pars.mq2;
   pars.mq2(2,2) = 1.2*MS*MS;
   pars.ml2(2,2) = 1.2*MS*MS;
   pars.Au(2,2) = MS + pars.mu/tb;
   pars.Ad(2,2) = -MS;
   pars.Ae(2,2) = -MS;
   pars.Yu(2,2) = 0.86;
   pars.Yd(2,2) = 0.3;
   pars.Ye(2,2) = 0.2;
   pars.MA = MS;
   pars.MG = MS;

   return pars;
}

} // anonymous namespace

// This test ensures that the mixing angle theta, calculated from a
// given sin(2 theta), yields the correct sign of cos(2 theta), also
// if cos(2 theta) < 0 (which is the case if mQ3 > mU3).
TEST_CASE("test_theta_from_s2t")
{
   const auto make = [] (bool reverse_order) {
      auto full = make_heavy_left_point();
      full.validate(false);

      auto pars = make_heavy_left_point();
      pars.MSt = full.MSt;
      pars.MSb = full.MSb;
      pars.MStau = full.MStau;
      pars.s2t = full.s2t;
      pars.s2b = full.s2b;
      pars.s2tau = full.s2tau;

      if (reverse_order) {
         pars.MSt = pars.MSt.reverse().eval();
         pars.MSb = pars.MSb.reverse().eval();
         pars.MStau = pars.MStau.reverse().eval();
         pars.s2t *= -1;
         pars.s2b *= -1;
         pars.s2tau *= -1;
      }

      pars.validate(false);

      return std::make_pair(full, pars);
   };

   for (const bool reverse_order: {false, true}) {
      const auto p = make(reverse_order);
      const auto& full = p.first;
      const auto& pars = p.second;

      INFO("reverse order: " << reverse_order);

      // check that there is a sizeable mixing with cos(2 theta) < 0
      CHECK(std::cos(2*full.theta_t) < -0.1);
      CHECK(std::cos(2*full.theta_b) < -0.1);
      CHECK(std::cos(2*full.theta_tau) < -0.1);
      CHECK(std::abs(full.s2t) > 0.1);
      CHECK(std::abs(full.s2b) > 0.1);
      CHECK(std::abs(full.s2tau) > 0.1);

      // theta is fixed by sin(2 theta) and cos(2 theta) up to theta -> theta + Pi
      CHECK(std::abs(std::sin(2*pars.theta_t) - std::sin(2*full.theta_t)) < 1e-12);
      CHECK(std::abs(std::cos(2*pars.theta_t) - std::cos(2*full.theta_t)) < 1e-12);
      CHECK(std::abs(std::sin(2*pars.theta_b) - std::sin(2*full.theta_b)) < 1e-12);
      CHECK(std::abs(std::cos(2*pars.theta_b) - std::cos(2*full.theta_b)) < 1e-12);
      CHECK(std::abs(std::sin(2*pars.theta_tau) - std::sin(2*full.theta_tau)) < 1e-12);
      CHECK(std::abs(std::cos(2*pars.theta_tau) - std::cos(2*full.theta_tau)) < 1e-12);
   }
}

// This test ensures that inconsistent or invalid mixing angles are
// rejected.
TEST_CASE("test_invalid_mixing_angles")
{
   SUBCASE("consistent theta and s2t") {
      auto point = make_heavy_left_point();
      point.theta_t = 0.1;
      point.s2t = std::sin(0.2);
      CHECK_NOTHROW(point.validate(false));
   }

   SUBCASE("inconsistent theta and s2t") {
      auto point = make_heavy_left_point();
      point.theta_t = 0.1;
      point.s2t = 0.5;
      CHECK_THROWS_AS(point.validate(false), std::runtime_error);
   }

   SUBCASE("|s2t| > 1") {
      auto point = make_heavy_left_point();
      point.s2b = 1.5;
      CHECK_THROWS_AS(point.validate(false), std::runtime_error);
   }
}

// This test ensures that negative off-diagonal soft-breaking squared
// sfermion mass parameters are accepted, while negative diagonal ones
// are rejected.
TEST_CASE("test_negative_soft_masses")
{
   SUBCASE("negative off-diagonal elements") {
      auto point = make_heavy_left_point();
      point.mq2(0,1) = point.mq2(1,0) = -1e4;
      point.md2(0,2) = point.md2(2,0) = -1e4;
      point.mu2(1,2) = point.mu2(2,1) = -1e4;
      point.ml2(0,1) = point.ml2(1,0) = -1e4;
      point.me2(0,2) = point.me2(2,0) = -1e4;
      CHECK_NOTHROW(point.validate(false));
   }

   SUBCASE("negative diagonal elements") {
      auto point = make_heavy_left_point();
      point.mu2(1,1) = -1e4;
      CHECK_THROWS_AS(point.validate(false), std::runtime_error);
   }
}

// This test ensures that the reason is given if no hierarchy is
// suitable for the given mass spectrum.
TEST_CASE("test_no_suitable_hierarchy_message")
{
   // Mst2 ~ 2 Msq
   auto point = make_heavy_left_point();
   point.mq2(2,2) = 4*point.scale*point.scale;

   std::string msg;

   try {
      himalaya::HierarchyCalculator(point, false).calculateDMh3L(false);
   } catch (const std::runtime_error& e) {
      msg = e.what();
   }

   INFO("message: " << msg);
   CHECK(msg.find("No suitable hierarchy found for Mst1 = ") != std::string::npos);
   CHECK(msg.find("1.3 Msq") != std::string::npos);
}
