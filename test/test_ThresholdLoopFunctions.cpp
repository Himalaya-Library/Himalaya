#include "doctest.h"
#include "himalaya/mh2_eft/ThresholdLoopFunctions.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>
#include <sstream>
#include <string>
#include <vector>


#define CHECK_CLOSE(a,b,eps) CHECK((a) == doctest::Approx(b).epsilon(eps))


const char PATH_SEPARATOR =
#ifdef _WIN32
   '\\';
#else
   '/';
#endif


double rel_diff(double x, double y)
{
   return (x - y)/std::max(std::fabs(x), std::fabs(y));
}


/// read data line-wise from file
template <class T>
std::vector<std::vector<T>> read_data(const std::string& filename)
{
   std::ifstream fstr(filename);
   std::string line;
   std::vector<std::vector<T>> data;

   while (std::getline(fstr, line)) {
      std::istringstream isstr(line);
      data.emplace_back((std::istream_iterator<T>(isstr)),
                        std::istream_iterator<T>());
   }

   return data;
}


std::string create_filename(const std::string& function_name)
{
   return std::string(TEST_DATA_DIR) + PATH_SEPARATOR + "data" +
                      PATH_SEPARATOR + function_name + ".txt";
}


template <class Fn>
void test_1(const std::string& function_name, Fn fn, double eps)
{
   const auto data = read_data<double>(create_filename(function_name));

   for (auto d: data) {
      const auto ex = d.at(1);
      const auto f = fn(d.at(0));
      INFO(function_name << "( " << d.at(0) << " ): expected: " << ex << ", observed: " << f << ", rel. dev.: " << rel_diff(ex, f));
      CHECK_CLOSE(ex, f, eps);
   }
}


template <class Fn>
void test_2(const std::string& function_name, Fn fn, double eps)
{
   const auto data = read_data<double>(create_filename(function_name));

   for (auto d: data) {
      const auto ex = d.at(2);
      const auto f = fn(d.at(0), d.at(1));
      INFO(function_name << "( " << d.at(0) << ", " << d.at(1) << "): expected: " << ex << ", observed: " << f << ", rel. dev.: " << rel_diff(ex, f));
      CHECK_CLOSE(ex, f, eps);
   }
}


template <class Fn>
void test_3(const std::string& function_name, Fn fn, double eps)
{
   const auto data = read_data<double>(create_filename(function_name));

   for (auto d: data) {
      const auto ex = d.at(3);
      const auto f = fn(d.at(0), d.at(1), d.at(2));
      INFO(function_name << "( " << d.at(0) << ", " << d.at(1) << ", " << d.at(2) << "): expected: " << ex << ", observed: " << f << ", rel. dev.: " << rel_diff(ex, f));
      CHECK_CLOSE(ex, f, eps);
   }
}


TEST_CASE("test_1")
{
   test_1("f1_", himalaya::mh2_eft::threshold_loop_functions::f1, 1e-11);
   test_1("f2_", himalaya::mh2_eft::threshold_loop_functions::f2, 1e-11);
   test_1("f3_", himalaya::mh2_eft::threshold_loop_functions::f3, 1e-11);
   test_1("f4_", himalaya::mh2_eft::threshold_loop_functions::f4, 1e-11);

   test_1("F1", himalaya::mh2_eft::threshold_loop_functions::F1, 1e-11);
   test_1("F2", himalaya::mh2_eft::threshold_loop_functions::F2, 1e-11);
   test_1("F3", himalaya::mh2_eft::threshold_loop_functions::F3, 1e-11);
   test_1("F4", himalaya::mh2_eft::threshold_loop_functions::F4, 1e-11);
   test_1("F5", himalaya::mh2_eft::threshold_loop_functions::F5, 1e-11);
   test_1("F6", himalaya::mh2_eft::threshold_loop_functions::F6, 1e-11);
   test_1("F7", himalaya::mh2_eft::threshold_loop_functions::F7, 1e-11);
}


TEST_CASE("test_2")
{
   test_2("f5_", himalaya::mh2_eft::threshold_loop_functions::f5, 1e-8);
   test_2("f6_", himalaya::mh2_eft::threshold_loop_functions::f6, 1e-10);
   test_2("f7_", himalaya::mh2_eft::threshold_loop_functions::f7, 1e-7);
   test_2("f8_", himalaya::mh2_eft::threshold_loop_functions::f8, 1e-9);

   test_2("F8", himalaya::mh2_eft::threshold_loop_functions::F8, 1e-8);
   test_2("F9", himalaya::mh2_eft::threshold_loop_functions::F9, 1e-11);
}


TEST_CASE("test_3")
{
   test_3("Phi", himalaya::mh2_eft::threshold_loop_functions::phi_xyz, 1e-13);
}


namespace {

/// |a - b| <= eps*max(|b|,1)
bool is_close_abs_rel(double a, double b, double eps)
{
   return std::abs(a - b) <= eps*std::max(std::abs(b), 1.);
}

} // anonymous namespace

// reference values calculated with the generic expressions in
// 200-digit arithmetic (limits at removable singularities)

/// F1-F4 for negative arguments, in particular x = -1
TEST_CASE("test_F1_F4_negative_arguments")
{
   using namespace himalaya::mh2_eft::threshold_loop_functions;

   const struct { double (*f)(double); double x, expected; } data[] = {
      {F1, -1.0,        -1.0},
      {F1, -1.00000001, -0.99999999999999998},
      {F1, -0.99999999, -0.99999999999999998},
      {F1, -0.995,      -0.99999581241635301},
      {F1, -0.5,        -0.92419624074659375},
      {F1, -3.0,        -0.82395921650108227},
      {F2, -1.0,        1.0},
      {F2, -1.00000001, 0.99999999999999996},
      {F2, -0.99999999, 0.99999999999999996},
      {F2, -0.995,      0.9999899498299099},
      {F2, -0.5,        0.82797493831062497},
      {F2, -3.0,        0.62988529640929388},
      {F3, -1.0,        -1.0},
      {F3, -1.00000001, -1.0000000055555555},
      {F3, -0.99999999, -0.99999999444444437},
      {F3, -0.995,      -0.99721108328470774},
      {F3, -0.5,        -0.57920668311716667},
      {F3, -3.0,        -1.2905409175450037},
      {F4, -1.0,        -1.0},
      {F4, -1.00000001, -0.99999999666666669},
      {F4, -0.99999999, -1.0000000033333334},
      {F4, -0.995,      -1.0016666498953402},
      {F4, -0.5,        -1.13118997532425},
      {F4, -3.0,        -0.54401019587472943},
   };

   for (const auto& d: data) {
      const double val = d.f(d.x);
      INFO("x = " << d.x << ", value = " << val << ", expected = " << d.expected);
      CHECK(is_close_abs_rel(val, d.expected, 1e-9));
   }
}

/// F8, F9, f5-f8 close to (+-1, +-1), for arguments with different
/// signs and for small arguments
TEST_CASE("test_two_argument_functions_special_points")
{
   using namespace himalaya::mh2_eft::threshold_loop_functions;

   const struct { double (*f)(double, double); double x1, x2, expected; } data[] = {
      {f5, 0.5,     -1.0,    0.72412578317779297},
      {f5, -1.0,    0.5,     0.72412578317779297},
      {f5, 1.0,     -1.0,    0.75},
      {f5, -1.0,    1.0,     0.75},
      {f5, 1.005,   -0.995,  0.75000937496874973},
      {f5, -1.0,    -1.01,   1.003752450319828},
      {f5, -1.0,    1.015,   0.75190295626202308},
      {f5, 0.0,     -1.0,    0.75},
      {f5, 0.0,     -1e-05,  0.74999999842306118},
      {f5, -0.0001, -0.0001, 0.74999964553466374},
      {f5, 0.0001,  0.00011, 0.74999961138525423},
      {f5, 0.01,    1.001,   0.75025810767193341},
      {f5, -1.0,    2.0,     0.95699373457765624},
      {f5, -1.0,    -3.0,    1.6948279446139408},
      {f6, 0.5,     -1.0,    0.33694303615492411},
      {f6, -1.0,    0.5,     0.33694303615492411},
      {f6, 1.0,     -1.0,    0.42857142857142857},
      {f6, -1.0,    1.0,     0.42857142857142857},
      {f6, 1.005,   -0.995,  0.42858571427678549},
      {f6, -1.0,    -1.03,   1.0170910574420287},
      {f6, -1.0,    1.015,   0.43288895037463065},
      {f6, 0.0,     -1.0,    0.42857142857142857},
      {f6, 1e-08,   0.0,     8.5714285714285411e-17},
      {f6, 0.0001,  0.0,     8.5714270782273349e-9},
      {f6, -0.0001, -0.0001, 2.5714278419708043e-8},
      {f6, -1.0,    2.0,     0.78925141447099999},
      {f7, 0.5,     -1.0,    3.434405012337875},
      {f7, -1.0,    0.5,     3.434405012337875},
      {f7, 1.0,     -1.0,    3.0},
      {f7, -1.0,    1.0,     3.0},
      {f7, 1.015,   -0.985,  2.999774984812012},
      {f7, -1.0,    1.01,    2.9900002970213007},
      {f7, -1.0,    1.015,   2.9850009974737701},
      {f7, -1.0,    0.99,    3.0099996969784422},
      {f7, 0.0,     -1.0,    3.0},
      {f7, 0.0001,  0.0001,  5.999996984277361},
      {f7, 0.0001,  0.00011, 5.9999966924820958},
      {f7, -0.0001, -0.0001, 5.999996984277361},
      {f7, -1.0,    -3.0,    0.15586235569115266},
      {f8, 0.5,     -1.0,    -0.32069937345776562},
      {f8, -1.0,    0.5,     -0.32069937345776562},
      {f8, 1.0,     -1.0,    0.0},
      {f8, -1.0,    1.0,     0.0},
      {f8, 1.005,   -0.995,  0.0049999874998660199},
      {f8, -1.0,    -1.0,    -1.0},
      {f8, -1.005,  -0.995,  -0.99999749997321414},
      {f8, -1.0,    -1.01,   -0.99999007457356194},
      {f8, 0.0,     -1.0,    -0.75},
      {f8, -0.0001, 1e-05,   -0.0001349999762475293},
      {f8, -1.0,    2.0,     0.31559498766212499},
      {F8, 1e-08,   0.0,     -1.9999999999999926},
      {F8, 1e-05,   0.0,     -1.9999999953948298},
      {F8, 0.01,    0.999,   -0.0018002977170714974},
      {F8, 0.01,    1.0,     0.00019983575834587208},
      {F8, -0.01,   0.999,   -0.0018002977170714974},
      {F8, 0.0001,  0.0001,  -1.9999992831727594},
      {F8, 0.0001,  0.00011, -1.9999992123856378},
      {F9, 0.0001,  1e-08,   36.841361487904734},
      {F9, 1e-05,   1e-08,   46.051674233437341},
      {F9, 0.0001,  1e-05,   36.74832811886211},
      {F9, 0.0001,  0.0001,  34.841362204731971},
      {F9, 0.0001,  0.00011, 34.644689560028939},
      {F9, 1e-08,   1e-08,   71.682722975809476},
      {F9, 1e-08,   0.0,     73.682722975809469},
      {F9, 0.0001,  0.0,     36.841361856318349},
      {F9, 0.0001,  0.001,   27.538015281226375},
      {F9, 0.0001,  0.1,     9.3033465750919738},
      {F9, 0.01,    1.001,   1.9963623295785794},
      {F9, 0.01,    -1.001,  1.9963623295785794},
      {F9, -0.0001, 1e-08,   36.841361487904734},
   };

   for (const auto& d: data) {
      const double val = d.f(d.x1, d.x2);
      INFO("x1 = " << d.x1 << ", x2 = " << d.x2 << ", value = " << val << ", expected = " << d.expected);
      CHECK(is_close_abs_rel(val, d.expected, 1e-9));
      // f(x1,x2) = f(x2,x1)
      CHECK(is_close_abs_rel(d.f(d.x2, d.x1), d.expected, 1e-9));
   }

   // F9 diverges logarithmically for x1, x2 -> 0
   CHECK(F9(0., 0.) == std::numeric_limits<double>::infinity());
}

/// phi_xyz close to the threshold sqrt(x) + sqrt(y) = sqrt(z) with one
/// small mass
TEST_CASE("test_phi_xyz_close_to_threshold")
{
   using namespace himalaya::mh2_eft::threshold_loop_functions;

   const struct { double x, y, z, expected; } data[] = {
      {343.120191606,   0.0114577265961,  349.931654014, 0.54232962381353698},
      {0.0014347536313, 6.65203049882,    6.35068483862, 0.042876798229432682},
      {19.768887565,    0.00100934636279, 20.2046329868, 0.032486585144974728},
      {1e-08,           0.99979,          1.0,           4.1909465204369897e-8},
   };

   for (const auto& d: data) {
      const double val = phi_xyz(d.x, d.y, d.z);
      INFO("x = " << d.x << ", y = " << d.y << ", z = " << d.z << ", value = " << val << ", expected = " << d.expected);
      CHECK(std::abs(val - d.expected) <= 1e-10*std::abs(d.expected));
   }
}

/// dimensionless Phi(u,v): reference values, symmetries and relation
/// to phi_xyz
TEST_CASE("test_phi_uv")
{
   using namespace himalaya::mh2_eft::threshold_loop_functions;

   // Phi(1,1) = 4 Cl2(Pi/3)/Sqrt[3]
   CHECK_CLOSE(phi_uv(1.0, 1.0), 2.3439072386894589, 1e-14);

   // obtained from the phi_xyz values in test_phi_xyz_close_to_threshold
   const struct { double u, v, expected; } data[] = {
      {3.2742755520029638e-5 , 0.98053487779722983, 12.438543292934088},
      {0.00021568656841764483, 0.95469869534520993, 10.662370570012016},
      {4.9956183982625254e-5 , 0.97843339089184747, 12.023713179293376},
   };

   for (const auto& d: data) {
      INFO("u = " << d.u << ", v = " << d.v);
      CHECK_CLOSE(phi_uv(d.u, d.v), d.expected, 1e-9);
   }

   // Phi(u,v) = Phi(v,u) = Phi(1/u,v/u)/u = Phi(1/v,u/v)/v and
   // phi_xyz(x,y,z) = Delta(x,y,z) Phi(x/z,y/z)/(2z)
   const struct { double x, y, z; } xyz[] = {
      {1.0, 2.0, 3.0},   // lambda^2 < 0
      {0.1, 0.2, 3.0},   // lambda^2 > 0
      {1.0, 1.0, 1.5},   // lambda^2 < 0, x = y
      {0.5, 7.0, 2.0},   // lambda^2 > 0
      {4.0, 4.0, 1.0},   // lambda^2 < 0, z smallest
   };

   for (const auto& d: xyz) {
      INFO("x = " << d.x << ", y = " << d.y << ", z = " << d.z);
      const double u = d.x/d.z, v = d.y/d.z;
      const double phi = phi_uv(u, v);
      CHECK(std::isfinite(phi));
      CHECK_CLOSE(phi_uv(v, u), phi, 1e-12);
      CHECK_CLOSE(phi_uv(1/u, v/u)/u, phi, 1e-12);
      CHECK_CLOSE(phi_uv(1/v, u/v)/v, phi, 1e-12);
      CHECK_CLOSE(phi_xyz(d.x, d.y, d.z),
                  delta_xyz(d.x, d.y, d.z)*phi/(2*d.z), 1e-12);
   }
}
