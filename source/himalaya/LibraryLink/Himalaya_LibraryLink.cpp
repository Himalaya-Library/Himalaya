// ====================================================================
// This file is part of Himalaya.
//
// Himalaya is licenced under the GNU General Public License (GNU GPL)
// version 3.
// ====================================================================

#include "himalaya/HierarchyCalculator.hpp"

#include "himalaya/mh2_eft/Mh2EFTCalculator.hpp"
#include "himalaya/mh2_fo/MSSM_mass_eigenstates.hpp"

#include <array>
#include <iostream>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include <mathlink.h>
#include <WolframLibrary.h>

namespace himalaya {
namespace {

/********************* put types *********************/

inline void MLPut(MLINK link, const std::string& s)
{
   MLPutSymbol(link, s.c_str());
}

inline void MLPut(MLINK link, int c)
{
   MLPutInteger(link, c);
}

/*
inline void MLPut(MLINK link, double c)
{
   MLPutReal(link, c);
}
*/

/*
inline void MLPut(MLINK link, std::complex<double> c)
{
   if (std::imag(c) == 0.) {
      MLPutReal(link, std::real(c));
   } else {
      MLPutFunction(link, "Complex", 2);
      MLPutReal(link, std::real(c));
      MLPutReal(link, std::imag(c));
   }
}
*/

template <int M>
void MLPut(MLINK link, const Eigen::Array<double,M,1>& a)
{
   double v[M];
   for (int i = 0; i < M; i++)
      v[i] = a(i);
   MLPutRealList(link, static_cast<double*>(v), M);
}

template <int M>
void MLPut(MLINK link, const Eigen::Matrix<double,M,1>& m)
{
   const Eigen::Array<double,M,1> a(m.array());
   MLPut(link, a);
}

template <int M, int N>
void MLPut(MLINK link, const Eigen::Matrix<double,M,N>& m)
{
   double mat[M][N];
   for (int i = 0; i < M; i++)
      for (int k = 0; k < N; k++)
         mat[i][k] = m(i, k);

   long dims[] = { M, N };
   MLPutDoubleArray(link, reinterpret_cast<double*>(mat), dims, nullptr, 2);
}

template <int M>
void MLPut(MLINK link, const Eigen::Array<std::complex<double>,M,1>& a)
{
   MLPutFunction(link, "List", M);
   for (int i = 0; i < M; i++)
      MLPut(link, a(i));
}

template <int M>
void MLPut(MLINK link, const Eigen::Matrix<std::complex<double>,M,1>& m)
{
   const Eigen::Array<std::complex<double>,M,1> a(m.array());
   MLPut(link, a);
}

template <int M, int N>
void MLPut(MLINK link, const Eigen::Matrix<std::complex<double>,M,N>& m)
{
   MLPutFunction(link, "List", M);
   for (int i = 0; i < M; i++) {
      MLPutFunction(link, "List", N);
      for (int k = 0; k < N; k++)
         MLPut(link, m(i,k));
   }
}

template <class T, std::size_t N>
void MLPut(MLINK link, const std::array<T,N>& a)
{
   MLPutFunction(link, "List", N);
   for (std::size_t i = 0; i < N; i++)
      MLPut(link, a[i]);
}

/********************* put rules to types *********************/

void MLPutRule(MLINK link, const std::string& name)
{
   MLPutFunction(link, "Rule", 2);
   MLPutUTF8Symbol(link, reinterpret_cast<const unsigned char*>(name.c_str()), name.size());
}

template <class T1>
void MLPutRuleTo(MLINK link, T1 t, const std::string& name)
{
   MLPutRule(link, name);
   MLPut(link, t);
}

/******************************************************************/

void put_message(MLINK link,
                 const std::string& message_function,
                 const std::string& message_str)
{
   MLPutFunction(link, "CompoundExpression", 2);
   MLPutFunction(link, message_function.c_str(), 1);
   MLPutUTF8String(link, reinterpret_cast<const unsigned char*>(message_str.c_str()), message_str.size());
}

/******************************************************************/

class Redirect_output {
public:
   explicit Redirect_output(MLINK link_) noexcept
      : link(link_)
      , old_cout(std::cout.rdbuf(buffer.rdbuf()))
      , old_cerr(std::cerr.rdbuf(buffer.rdbuf()))
      {}
   Redirect_output(const Redirect_output&) = delete;
   Redirect_output(Redirect_output&&) noexcept = delete;
   ~Redirect_output() {
      std::cout.rdbuf(old_cout);
      std::cerr.rdbuf(old_cerr);
      flush();
   }
   Redirect_output& operator=(const Redirect_output&) = delete;
   Redirect_output& operator=(Redirect_output&& other) noexcept = delete;

   void flush() {
      std::string line;
      while (std::getline(buffer, line)) {
         put_message(link, "HimalayaInfoMessage", line);
      }
   }

private:
   MLINK link;               ///< redirect to this link
   std::stringstream buffer; ///< buffer caching stdout
   std::streambuf* old_cout; ///< original stdout buffer
   std::streambuf* old_cerr; ///< original stderr buffer
};

/******************************************************************/

long number_of_args(MLINK link, const std::string& head)
{
   long argc = 0;

   if (!MLCheckFunction(link, head.c_str(), &argc))
      std::cerr << "Error: argument is not a " << head << std::endl;

   return argc;
}

/******************************************************************/

bool check_number_of_args(MLINK link, long number_of_arguments,
                          const std::string& function_name)
{
   const auto n_given = number_of_args(link, "List");
   const bool ok = n_given == number_of_arguments;

   if (!ok) {
      std::cerr << "Error: " << function_name << " expects "
                << number_of_arguments << " argument ("
                << n_given << " given)." << std::endl;
   }

   return ok;
}

/******************************************************************/

std::vector<double> read_list(MLINK link)
{
   int N = 0;

   if (!MLTestHead(link, "List", &N)) {
      throw std::runtime_error("HimalayaCalculateDMh3L expects a list"
                               " as the only argument!");
   }

   std::vector<double> vec(N, 0.);

   for (int i = 0; i < N; i++) {
      double val = 0.;
      if (!MLGetReal64(link, &val)) {
         throw std::runtime_error("Cannot read " + std::to_string(i)
                                  + "'th value of parameter list!");
      }
      vec[i] = val;
   }

   if (!MLNewPacket(link))
      throw std::runtime_error("Cannot create new packet!");

   return vec;
}

/******************************************************************/

struct Data {
   himalaya::Parameters pars{};
   bool bottom{false};
   int loopOrder{3};
   bool verbose{true};
};

/******************************************************************/

Data make_data(const std::vector<double>& parsvec)
{
   const int N_input_parameters = 127; // number of Himalaya input parameters

   if (parsvec.size() != N_input_parameters) {
      throw std::runtime_error("HimalayaCalculateDMh3L expects "
                               + std::to_string(N_input_parameters) + ", but "
                               + std::to_string(parsvec.size()) + " given!");
   }

   int c = 0; // counter

   const bool bottom = parsvec.at(c++);
   const int loopOrder = parsvec.at(c++);
   const bool verbose = parsvec.at(c++);

   if (loopOrder < 0 || loopOrder > 3) {
      throw std::runtime_error("loopOrder must be 0, 1, 2 or 3, but "
                               + std::to_string(loopOrder) + " given!");
   }

   himalaya::Parameters pars;
   pars.scale = parsvec.at(c++);
   pars.mu = parsvec.at(c++);
   pars.g1 = parsvec.at(c++);
   pars.g2 = parsvec.at(c++);
   pars.g3 = parsvec.at(c++);
   pars.vd = parsvec.at(c++);
   pars.vu = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.mq2(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.md2(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.mu2(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.ml2(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.me2(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.Au(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.Ad(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.Ae(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.Yu(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.Yd(i,k) = parsvec.at(c++);
   for (int i = 0; i < 3; i++)
      for (int k = 0; k < 3; k++)
         pars.Ye(i,k) = parsvec.at(c++);
   pars.MA = parsvec.at(c++);
   pars.M1 = parsvec.at(c++);
   pars.M2 = parsvec.at(c++);
   pars.MG = parsvec.at(c++);

   const double MW = parsvec.at(c++);
   const double MZ = parsvec.at(c++);
   const double Mt = parsvec.at(c++);
   const double Mb = parsvec.at(c++);
   const double Mtau = parsvec.at(c++);

   if (MW > 0) pars.MW = MW;
   if (MZ > 0) pars.MZ = MZ;
   if (Mt > 0) pars.Mt = Mt;
   if (Mb > 0) pars.Mb = Mb;
   if (Mtau > 0) pars.Mtau = Mtau;

   Eigen::Vector2d MSt, MSb, MStau;
   MSt(0) = parsvec.at(c++);
   MSt(1) = parsvec.at(c++);
   MSb(0) = parsvec.at(c++);
   MSb(1) = parsvec.at(c++);
   MStau(0) = parsvec.at(c++);
   MStau(1) = parsvec.at(c++);
   const double s2t = parsvec.at(c++);
   const double s2b = parsvec.at(c++);
   const double s2tau = parsvec.at(c++);

   if (MSt.minCoeff() > 0. && std::abs(s2t) <= 1.) {
      pars.MSt = MSt;
      pars.s2t = s2t;
   }

   if (MSb.minCoeff() > 0. && std::abs(s2b) <= 1.) {
      pars.MSb = MSb;
      pars.s2b = s2b;
   }

   if (MStau.minCoeff() > 0. && std::abs(s2tau) <= 1.) {
      pars.MStau = MStau;
      pars.s2tau = s2tau;
   }

   pars.validate(verbose);

   if (c != N_input_parameters) {
      throw std::runtime_error(
         "Bug: Expecting to read " + std::to_string(N_input_parameters) +
         " input parameters from input vector of size " +
         std::to_string(parsvec.size()) + ", but only " + std::to_string(c) +
         " parameters have been read.");
   }

   return Data{pars, bottom, loopOrder, verbose};
}

/******************************************************************/

struct Results {
   using Loop_corrections = std::tuple<double,double,double,double>;

   himalaya::HierarchyObject ho{false};
   int loopOrder{3};       ///< loop order of the corrections
   Loop_corrections eft{}; ///< fixed-order corrections for v^2 << MS^2
   Loop_corrections fo{};  ///< fixed-order corrections
   Loop_corrections fo_dom{}; ///< fixed-order corrections O(at*(at + as))
};

/******************************************************************/

Results calculate_results(const Data& data)
{
   Results res;
   res.loopOrder = data.loopOrder;

   if (data.loopOrder > 2) {
      himalaya::HierarchyCalculator hc(data.pars, data.verbose);
      res.ho = hc.calculateDMh3L(data.bottom);

      const auto dmh2_eft_0l = res.ho.getDMh2EFTAt(0);
      const auto dmh2_eft_1l = res.ho.getDMh2EFTAt(1);
      const auto dmh2_eft_2l = res.ho.getDMh2EFTAt(2);
      const auto dmh2_eft_3l = res.ho.getDMh2EFTAt(3);

      res.eft =
         std::make_tuple(dmh2_eft_0l, dmh2_eft_1l, dmh2_eft_2l, dmh2_eft_3l);

      const auto dmh2_fo_0l = res.ho.getDMh2FO(0);
      const auto dmh2_fo_1l = res.ho.getDMh2FO(1);
      const auto dmh2_fo_2l = res.ho.getDMh2FO(2);
      const auto dmh2_fo_3l = res.ho.getDMh2FO(3);

      const auto dmh2_fo_0l_at = res.ho.getDMh2FOAt(0);
      const auto dmh2_fo_1l_at = res.ho.getDMh2FOAt(1);
      const auto dmh2_fo_2l_at = res.ho.getDMh2FOAt(2);
      const auto dmh2_fo_3l_at = res.ho.getDMh2FOAt(3);

      res.fo = std::make_tuple(dmh2_fo_0l, dmh2_fo_1l, dmh2_fo_2l, dmh2_fo_3l);
      res.fo_dom =
         std::make_tuple(dmh2_fo_0l_at, dmh2_fo_1l_at, dmh2_fo_2l_at, dmh2_fo_3l_at);
   } else {
      // no hierarchy selected
      res.ho = himalaya::HierarchyObject(data.bottom);
      res.ho.setSuitableHierarchy(-1);

      // calculate fixed-order corrections for v^2 << MS^2
      himalaya::mh2_eft::Mh2EFTCalculator meft(data.pars);
      const auto dmh2_eft_0l = meft.getDeltaMh2EFT0Loop();
      const auto dmh2_eft_1l = meft.getDeltaMh2EFT1Loop(1,1);
      const auto dmh2_eft_2l = meft.getDeltaMh2EFT2Loop(1,1);
      const auto zero = 0.;

      res.eft = std::make_tuple(dmh2_eft_0l, dmh2_eft_1l, dmh2_eft_2l, 0.);

      // calculate fixed-order corrections
      himalaya::mh2_fo::MSSM_mass_eigenstates mfo(data.pars);
      const auto dmh2_fo = mfo.calculate_Mh2(); // 0L, 1L, 2L

      // calculate fixed-order corrections O(at*(at + as))
      himalaya::mh2_fo::MSSM_mass_eigenstates mfo_dom(data.pars, true);
      const auto dmh2_fo_dom = mfo_dom.calculate_Mh2(); // 0L, 1L, 2L

      res.fo = std::tuple_cat(dmh2_fo, std::tie(zero));
      res.fo_dom = std::tuple_cat(dmh2_fo_dom, std::tie(zero));
   }

   return res;
}

/******************************************************************/

/// sets all corrections beyond the given loop order to zero
void truncate(Eigen::Vector4d& corrections, int loopOrder)
{
   for (int i = loopOrder + 1; i < 4; i++) {
      corrections(i) = 0.;
   }
}

/// sets all corrections beyond the given loop order to zero
void truncate(std::array<Eigen::Matrix2d,4>& corrections, int loopOrder)
{
   for (int i = loopOrder + 1; i < 4; i++) {
      corrections[i].setZero();
   }
}

/******************************************************************/

void put_result(const Results& res, MLINK link)
{
   MLPutFunction(link, "List", 13);

   const auto& ho = res.ho;
   const auto& eft = res.eft;
   const auto& fo = res.fo;
   const auto& fo_dom = res.fo_dom;

   const auto hierarchy = ho.getSuitableHierarchy();
   const std::string hierarchy_name =
      hierarchy == -1 ? "None" : ho.getH3mHierarchyNotation(hierarchy);
   const std::string msf = ho.getIsAlphab() ? "MsbottomMDRPrime" : "MstopMDRPrime";

   Eigen::Vector4d expansion_uncertainty;
   expansion_uncertainty << 0., ho.getDMhExpUncertainty(1),
      ho.getDMhExpUncertainty(2), ho.getDMhExpUncertainty(3);

   Eigen::Vector4d lambda;
   lambda << ho.getDLambda(0), ho.getDLambda(1),
             ho.getDLambda(2), ho.getDLambda(3);

   Eigen::Vector4d lambda_uncertainty;
   lambda_uncertainty << 0., 0., 0., ho.getDLambdaUncertainty(3);

   Eigen::Vector4d lambda_shift_DRp_to_MS;
   lambda_shift_DRp_to_MS <<
      ho.getDLambdaDRbarPrimeToMSbarShift(0),
      ho.getDLambdaDRbarPrimeToMSbarShift(1),
      ho.getDLambdaDRbarPrimeToMSbarShift(2),
      ho.getDLambdaDRbarPrimeToMSbarShift(3);

   // Note: std::array instead of std::vector, because std::vector
   // does not respect the alignment of fixed-size vectorizable Eigen
   // types before C++17.
   std::array<Eigen::Matrix2d,4> Mh2{
      ho.getDMh(0), ho.getDMh(1), ho.getDMh(2), ho.getDMh(3)
   };

   std::array<Eigen::Matrix2d,4> Mh2_shift_DRp_to_MDRp{
      Eigen::Matrix2d::Zero(), Eigen::Matrix2d::Zero(),
      Eigen::Matrix2d::Zero(), ho.getDMhDRbarPrimeToMDRbarPrimeShift()
   };

   std::array<Eigen::Matrix2d,4> Mh2_shift_DRp_to_H3m{
      Eigen::Matrix2d::Zero(), Eigen::Matrix2d::Zero(),
      Eigen::Matrix2d::Zero(), ho.getDMhDRbarPrimeToH3mShift()
   };

   Eigen::Vector4d Mh2_eft;
   Mh2_eft << std::get<0>(eft), std::get<1>(eft),
              std::get<2>(eft), std::get<3>(eft);

   Eigen::Vector4d Mh2_fo;
   Mh2_fo << std::get<0>(fo), std::get<1>(fo),
             std::get<2>(fo), std::get<3>(fo);

   Eigen::Vector4d Mh2_fo_dominant;
   Mh2_fo_dominant << std::get<0>(fo_dom), std::get<1>(fo_dom),
                      std::get<2>(fo_dom), std::get<3>(fo_dom);

   // set all corrections beyond the requested loop order to zero
   truncate(expansion_uncertainty, res.loopOrder);
   truncate(lambda, res.loopOrder);
   truncate(lambda_uncertainty, res.loopOrder);
   truncate(lambda_shift_DRp_to_MS, res.loopOrder);
   truncate(Mh2, res.loopOrder);
   truncate(Mh2_shift_DRp_to_MDRp, res.loopOrder);
   truncate(Mh2_shift_DRp_to_H3m, res.loopOrder);
   truncate(Mh2_eft, res.loopOrder);
   truncate(Mh2_fo, res.loopOrder);
   truncate(Mh2_fo_dominant, res.loopOrder);

   MLPutRuleTo(link, hierarchy, "hierarchyID");
   MLPutRuleTo(link, hierarchy_name, "hierarchyName");
   MLPutRuleTo(link, ho.getMDRMasses(), msf);
   MLPutRuleTo(link, Mh2, "Mh2");
   MLPutRuleTo(link, Mh2_shift_DRp_to_MDRp, "Mh2ShiftDRbarPrimeToMDRPrime");
   MLPutRuleTo(link, Mh2_shift_DRp_to_H3m, "Mh2ShiftDRbarPrimeToH3m");
   MLPutRuleTo(link, expansion_uncertainty, "expansionUncertainty");
   MLPutRuleTo(link, Mh2_eft, "Mh2EFTAt");
   MLPutRuleTo(link, Mh2_fo, "Mh2FO");
   MLPutRuleTo(link, Mh2_fo_dominant, "Mh2FOAt");
   MLPutRuleTo(link, lambda, "lambda");
   MLPutRuleTo(link, lambda_uncertainty, "lambdaUncertainty");
   MLPutRuleTo(link, lambda_shift_DRp_to_MS, "lambdaShiftDRbarPrimeToMSbar");

   MLEndPacket(link);
}

} // anonymous namespace
} // namespace himalaya

extern "C" {

/******************************************************************/

DLLEXPORT int HimalayaCalculateDMh3L(
   WolframLibraryData /* libData */, MLINK link)
{
   using namespace himalaya;

   if (!check_number_of_args(link, 1, "HimalayaCalculateDMh3L"))
      return LIBRARY_TYPE_ERROR;

   try {
      Redirect_output rd(link);

      const auto res = calculate_results(make_data(read_list(link)));

      rd.flush();

      put_result(res, link);
   } catch (const std::exception& e) {
      put_message(link, "HimalayaErrorMessage", e.what());
      MLPutSymbol(link, "$Failed");
   } catch (...) {
      put_message(link, "HimalayaErrorMessage", "An unknown exception has been thrown.");
      MLPutSymbol(link, "$Failed");
   }

   return LIBRARY_NO_ERROR;
}

/******************************************************************/

DLLEXPORT mint WolframLibrary_getVersion()
{
   return WolframLibraryVersion;
}

/******************************************************************/

DLLEXPORT int WolframLibrary_initialize(WolframLibraryData /* libData */)
{
   return LIBRARY_NO_ERROR;
}

} // extern "C"
