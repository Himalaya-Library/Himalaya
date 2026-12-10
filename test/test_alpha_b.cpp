#include "doctest.h"

#include "himalaya/HierarchyCalculator.hpp"
#include "himalaya/mh2l/DSZHiggs.hpp"

#include <cmath>
#include <utility>

#include <Eigen/Core>

namespace {

Eigen::Matrix2d swap_diagonal(Eigen::Matrix2d m)
{
   std::swap(m(0,0), m(1,1));
   return m;
}

double rel_diff(const Eigen::Matrix2d& a, const Eigen::Matrix2d& b)
{
   return (a - b).norm() / a.norm();
}

/// parameter point with large tan(beta) and sizeable sbottom mixing
himalaya::Parameters make_point()
{
   const double MS = 2000., MS2 = MS*MS, tb = 30., beta = std::atan(tb);

   himalaya::Parameters P;
   P.scale = MS;
   P.mu = 0.8*MS;
   P.g1 = 0.46;
   P.g2 = 0.65;
   P.g3 = 1.166;
   P.MW = 91.1876; // MW = MZ, i.e. sin(theta_W) = 0, to avoid
   P.MZ = 91.1876; // sw2-dependent D-terms in the mean squark mass
   P.vd = 246*std::cos(beta);
   P.vu = 246*std::sin(beta);
   P.mq2 << MS2, 0, 0, 0, MS2, 0, 0, 0, 1.1*MS2;
   P.md2 << MS2, 0, 0, 0, MS2, 0, 0, 0, 0.8*MS2;
   P.mu2 << MS2, 0, 0, 0, MS2, 0, 0, 0, 0.9*MS2;
   P.ml2 << MS2, 0, 0, 0, MS2, 0, 0, 0, MS2;
   P.me2 = P.ml2;
   P.Au(2,2) = 2*MS + P.mu/tb;
   P.Ad(2,2) = -1.5*MS;
   P.Mt = 150.;
   P.Mb = 2.5;
   P.Mtau = 1.7;
   P.MA = MS;
   P.M1 = MS;
   P.M2 = MS;
   P.MG = MS;
   P.validate(false);

   return P;
}

/**
 * Returns the parameter point where the bottom sector of P is moved
 * into the top sector and vu <-> vd, such that the O(αt*αs^n)
 * corrections of the returned point are the O(αb*αs^n) corrections
 * of P with Hu <-> Hd interchanged.
 */
himalaya::Parameters mirror_bottom_to_top(const himalaya::Parameters& P)
{
   himalaya::Parameters Q = P;
   std::swap(Q.vu, Q.vd);
   Q.Mt = P.Mb;
   Q.Yu = P.Yd;
   Q.MSt = P.MSb;
   Q.s2t = P.s2b;
   Q.theta_t = P.theta_b;
   Q.Au(2,2) = P.Ad(2,2);
   Q.mu2(2,2) = P.md2(2,2);
   // keep the mean squark mass invariant: the D-term of the
   // left-handed sbottom, -1/2 MZ^2 cos(2beta), changes sign under
   // vu <-> vd
   const double c2b = (P.vd*P.vd - P.vu*P.vu)/(P.vd*P.vd + P.vu*P.vu);
   Q.mq2(2,2) = P.mq2(2,2) - P.MZ*P.MZ*c2b;

   return Q;
}

} // anonymous namespace

// The O(αb*αs^n) corrections must be equal to the O(αt*αs^n)
// corrections with top -> bottom, tan(beta) -> 1/tan(beta) and Hu <->
// Hd interchanged.
TEST_CASE("test_alpha_b_mirror_symmetry")
{
   const auto P = make_point();
   const auto Q = mirror_bottom_to_top(P);

   himalaya::HierarchyCalculator hcP(P, false);
   himalaya::HierarchyCalculator hcQ(Q, false);

   const auto hb = hcP.calculateDMh3L(true);  // O(αb*αs^n) at P
   const auto ht = hcQ.calculateDMh3L(false); // O(αt*αs^n) at mirrored point

   const double eps = 1e-10;

   CHECK(hb.getSuitableHierarchy() == ht.getSuitableHierarchy());

   for (int i = 1; i <= 3; i++) {
      INFO("loop order " << i);
      CHECK(rel_diff(hb.getDMh(i), swap_diagonal(ht.getDMh(i))) < eps);
   }

   CHECK(rel_diff(hb.getDMhDRbarPrimeToMDRbarPrimeShift(),
                  swap_diagonal(ht.getDMhDRbarPrimeToMDRbarPrimeShift())) < eps);
   CHECK(rel_diff(hb.getDMhDRbarPrimeToH3mShift(),
                  swap_diagonal(ht.getDMhDRbarPrimeToH3mShift())) < eps);
   CHECK(hb.getDMhExpUncertainty(3) == doctest::Approx(ht.getDMhExpUncertainty(3)).epsilon(eps));
}

// The 2-loop O(αb*αs) correction must coincide with the one used in
// the fixed-order calculation.
TEST_CASE("test_alpha_b_2loop")
{
   const auto P = make_point();

   himalaya::HierarchyCalculator hc(P, false);
   const auto ho = hc.calculateDMh3L(true);

   const Eigen::Matrix2d expected = himalaya::mh2l::delta_mh2_2loop_ab_as(
      P.Mb*P.Mb, P.MG, P.MSb(0)*P.MSb(0), P.MSb(1)*P.MSb(1),
      std::sin(P.theta_b), std::cos(P.theta_b), P.scale*P.scale, -P.mu,
      P.vd/P.vu, P.vu*P.vu + P.vd*P.vd, P.g3, 0);

   CHECK(rel_diff(ho.getDMh(2), expected) < 1e-10);
}

// The 3-loop O(αb*αs^2) EFT correction is not supported.  Therefore,
// the 3-loop EFT correction must be zero for αb, like the 3-loop Δλ,
// and must not contain parts of the O(αt*αs^2) correction.
TEST_CASE("test_alpha_b_3loop_EFT")
{
   const auto P = make_point();
   himalaya::HierarchyCalculator hc(P, false);

   const auto hb = hc.calculateDMh3L(true);
   const auto ht = hc.calculateDMh3L(false);

   CHECK(hb.getDLambda(3) == 0.);
   CHECK(hb.getDMh2EFTAt(3) == 0.);

   // the O(αt*αs^2) correction is still available
   CHECK(ht.getDMh2EFTAt(3) != 0.);

   // the lower orders are independent of αt/αb
   for (int l = 0; l < 3; l++) {
      CHECK(hb.getDMh2EFTAt(l) == ht.getDMh2EFTAt(l));
   }
}
