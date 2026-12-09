#include "doctest.h"

#include "himalaya/Himalaya_interface.hpp"

#include <cmath>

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
