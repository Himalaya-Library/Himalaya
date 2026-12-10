#include "doctest.h"
#include "himalaya/mh2l/DSZHiggs.hpp"
#include <cmath>

using namespace himalaya::mh2l;

namespace {

const double mt2 = 150.*150.;
const double mb2 = 2.5;
const double mtau2 = 3.;
const double mA2 = 25e6;
const double mst12 = 4900.*4900.;
const double mst22 = 5100.*5100.;
const double msb12 = 5000.*5000.;
const double msb22 = 5100.*5100.;
const double scale2 = 25e6;
const double mu = -5000.;
const double tanb = 20.;
const double vev2 = 245.*245.;

/// O((at + ab)^2) for given stop and sbottom mixing angles and masses
Eigen::Matrix2d at_at(double st, double ct, double mst1, double mst2,
                      double sb, double cb, double msb1, double msb2)
{
   return delta_mh2_2loop_at_at(
      mt2, mb2, mA2, mst1, mst2, msb1, msb2, st, ct, sb, cb,
      scale2, mu, tanb, vev2, 1, 0);
}

/// O(ab*atau) for given stau and sbottom mixing angles
Eigen::Matrix2d ab_atau(double stau, double ctau, double sb, double cb)
{
   return delta_mh2_2loop_ab_atau(
      mtau2, mb2, msb12, msb22, mst12, mst22, stau, ctau, sb, cb,
      scale2, mu, tanb, vev2, 1);
}

bool is_finite(const Eigen::Matrix2d& m)
{
   return m.allFinite();
}

bool is_close(const Eigen::Matrix2d& a, const Eigen::Matrix2d& b, double eps)
{
   return (a - b).cwiseAbs().maxCoeff() <= eps*b.cwiseAbs().maxCoeff();
}

} // anonymous namespace

/// The flip (s,c) -> (-s,-c) of a mixing angle only flips the sign of
/// both mass eigenstates and must not change the result.
TEST_CASE("test_at_at_sign_of_mixing_angle")
{
   const double st = 0.6, ct = 0.8, sb = 0.1, cb = std::sqrt(0.99);

   const auto ref = at_at(st, ct, mst12, mst22, sb, cb, msb12, msb22);

   CHECK(is_close(at_at(-st, -ct, mst12, mst22,  sb,  cb, msb12, msb22), ref, 1e-10));
   CHECK(is_close(at_at( st,  ct, mst12, mst22, -sb, -cb, msb12, msb22), ref, 1e-10));
   CHECK(is_close(at_at(-st, -ct, mst12, mst22, -sb, -cb, msb12, msb22), ref, 1e-10));
}

/// The O((at + ab)^2) corrections must be finite and continuous for
/// mixing angles close to pi/2.
TEST_CASE("test_at_at_maximal_angle")
{
   const double sb = 0.1, cb = std::sqrt(0.99);

   // stop mixing angle = pi/2
   {
      const auto ref = at_at(std::cos(2e-5), std::sin(2e-5), mst12, mst22, sb, cb, msb12, msb22);
      for (double c: {1e-6, 1e-10, 6.123e-17, 0.}) {
         INFO("cos(theta_t) = " << c);
         const auto val = at_at(std::sqrt(1 - c*c), c, mst12, mst22, sb, cb, msb12, msb22);
         CHECK(is_finite(val));
         CHECK(is_close(val, ref, 1e-3));
      }
   }

   // sbottom mixing angle = pi/2
   {
      const auto ref = at_at(0.6, 0.8, mst12, mst22, std::cos(2e-5), std::sin(2e-5), msb12, msb22);
      for (double c: {1e-6, 1e-10, 6.123e-17, 0.}) {
         INFO("cos(theta_b) = " << c);
         const auto val = at_at(0.6, 0.8, mst12, mst22, std::sqrt(1 - c*c), c, msb12, msb22);
         CHECK(is_finite(val));
         CHECK(is_close(val, ref, 1e-3));
      }
   }
}

/// The O(ab*atau) corrections must be finite and continuous for
/// mixing angles close to 0 and pi/2.
TEST_CASE("test_ab_atau_special_angles")
{
   const double s = 0.6, c = 0.8;

   const auto ref_tau_0 = ab_atau(1e-6, std::sqrt(1 - 1e-12), s, c);
   const auto ref_b_0   = ab_atau(s, c, 1e-6, std::sqrt(1 - 1e-12));

   CHECK(is_close(ab_atau(0., 1., s, c), ref_tau_0, 1e-4));
   CHECK(is_close(ab_atau(s, c, 0., 1.), ref_b_0, 1e-4));

   // angle pi/2 is equivalent to angle 0 with interchanged masses
   const auto ref_tau_pi2 = delta_mh2_2loop_ab_atau(
      mtau2, mb2, msb22, msb12, mst12, mst22, 0., 1., s, c,
      scale2, mu, tanb, vev2, 1);

   CHECK(is_close(ab_atau(1., 0., s, c), ref_tau_pi2, 1e-6));
   CHECK(is_finite(ab_atau(s, c, 1., 0.)));
}

/// For fixed masses and mixing angles, the O(ab*atau) corrections
/// S12 and S22 are proportional to mu and mu^2, respectively, for
/// small mu, while S11 is not suppressed.
TEST_CASE("test_ab_atau_mu_dependence")
{
   const double stau = 0.6, ctau = 0.8, sb = 0.1, cb = std::sqrt(0.99);
   const double mstau12 = 4900.*4900., mstau22 = 5100.*5100.;
   const double mu1 = 1., mu2 = 2.;

   const auto dmh = [&] (double mu) {
      return delta_mh2_2loop_ab_atau(
         mtau2, mb2, mstau12, mstau22, msb12, msb22, stau, ctau, sb, cb,
         scale2, mu, tanb, vev2, 0);
   };

   const auto r1 = dmh(mu1);
   const auto r2 = dmh(mu2);

   CHECK(std::abs(r1(0,0)) > 1e3*std::abs(r1(1,1)));
   CHECK(r2(0,1)/r1(0,1) == doctest::Approx(2).epsilon(1e-2));
   CHECK(r2(1,0)/r1(1,0) == doctest::Approx(2).epsilon(1e-2));
   CHECK(r2(1,1)/r1(1,1) == doctest::Approx(4).epsilon(1e-2));
}
