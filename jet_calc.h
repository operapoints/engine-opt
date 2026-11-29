#ifndef JET_CALC_H
#define JET_CALC_H

//#define EVAL_JET_CALC

#include <pagmo/problem.hpp>
#include <pagmo/types.hpp>
#include <unordered_map>
#include <string>
#include <cmath>
#include <stdexcept>
#include <iosfwd>

// Deterministic, component-grouped presentation of the optional diagnostics.
void print_jet_inspection(std::ostream& stream,
                          const std::unordered_map<std::string,double>& results);


#include <boost/math/tools/roots.hpp>

using namespace pagmo;

struct problem_jet_calc{
    public:
        // Two independent shafts: core compressor/HPT and outer aft fan/LPT.
        explicit problem_jet_calc(bool aft_fan = false, double min_isp = 2870.)
            : aft_fan_(aft_fan), min_isp_(min_isp) {
            if (!std::isfinite(min_isp) || min_isp <= 0.)
                throw std::invalid_argument("Minimum Isp must be finite and positive");
        }
        double get_min_isp() const { return min_isp_; }
        bool is_aft_fan() const { return aft_fan_; }
        std::size_t get_design_size() const { return aft_fan_ ? design_size + 8 : design_size; }
        std::pair<vector_double, vector_double> get_physical_bounds() const;
        vector_double normalize(const vector_double &physical) const;
        vector_double denormalize(const vector_double &normalized) const;
        // Fork's eight appended physical bounds; core bounds remain those of main.
        static constexpr double aft_lower[] = {-300., 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 0.015, 0.015};
        static constexpr double aft_upper[] = {0., 20000., 0.2, 0.2, 300., 0.2, 0.2, 0.2};
        // Fan efficiency remains provisional; the fork header was not supplied.
        double eta_fan = 0.85;
        // User-selected fan inlet relative tip Mach limit.
        double M_max_fan = 1.2;
        // Inspection-only mixed-flow layout. Positive angles point radially outward
        // from axial. Reinterpret A_Co as flow-normal area and u_Coa as meridional
        // speed for CAD; the optimizer's original meanline model is unchanged.
        static constexpr double compressor_exit_meridional_angle_deg = 55.0;
        static_assert(compressor_exit_meridional_angle_deg > -90.0 &&
                      compressor_exit_meridional_angle_deg < 90.0,
                      "Compressor CAD exit angle must lie strictly between -90 and 90 degrees");
        // Non-varying parameters
        // Define things like environment parameters and compenent efficiencies here
        // Physical bounds in design-vector order. Optimizer coordinates are in [0, 1]:
        // physical[i] = lower[i] + normalized[i] * (upper[i] - lower[i]).
        static constexpr double physical_lower[] = {
            0, 0, 600, 0.015, 0.015, 0.0001, 0, 0, 0.015, 0.015, 0.0001, 0.015
        };
        static constexpr double physical_upper[] = {
            20000, 300, 1100, 0.08, 0.08, 0.05, 0.2, 300, 0.2, 0.2, 0.05, 0.2
        };
        static constexpr std::size_t design_size = sizeof(physical_lower) / sizeof(physical_lower[0]);
        static_assert(sizeof(physical_upper) == sizeof(physical_lower), "Physical bounds must match");

        static constexpr double g = 9.8066;
        static constexpr const double R = 287.0;
        static constexpr double gam_c = 1.4;
        static constexpr double gam_h = 1.36;
        static constexpr double C_pc = R*(gam_c/(gam_c-1));
        static constexpr double C_ph = R*(gam_h/(gam_h-1));

        static constexpr double Ts_0 = 298.;
        static constexpr double Ps_0 = 101325.;
        static constexpr double Ps_6 = Ps_0;
        static constexpr double u_0 = 0.;

        static constexpr double h_ker = 43e+6;

        static constexpr double eta_C = 0.85;
        static constexpr double eta_T = 0.85;

        static constexpr double sigma_C = 1.6;

        static constexpr double min_phi_T = 0.4;
        static constexpr double max_phi_T = 0.8;
        static constexpr double min_psi_T = 1.0;
        static constexpr double max_psi_T = 2.0;

        static constexpr double rho_T = 8190.;// Inconel 718
        static constexpr double rho_C = 4450.;// Ti6Al4V
        static constexpr double sigma_max_T = 600000000.;// 600MPa for Inconel 718 at 1100K, source: https://www.vdm-metals.com/fileadmin/user_upload/Downloads/Data_Sheets/Data_Sheet_VDM_Alloy_718.pdf
        static constexpr double sigma_max_C = 880000000.;// 880MPa for Ti6Al4V
        static constexpr double FOS_T = 1.5;
        static constexpr double FOS_C = 1.5;

        //cost model constants
        static constexpr double AR_hpt = 2.0;
        static constexpr double Z_target = 0.85;
        static constexpr double mat_price = 80;
        static constexpr double mat_price_comp = 150;
        static constexpr double mat_price_diff = 150;
        static constexpr double tickness_ratio = 1.5;
        static constexpr double fab_tb = 1;
        static constexpr double mach_tb = 1.2;
        static constexpr double insp_tb = 0.3;
        static constexpr double fab_tv = 0.8;
        static constexpr double mach_tv = 0.8;
        static constexpr double insp_tv = 0.2;
        static constexpr double fab_comp = 2;
        static constexpr double mach_comp = 12;
        static constexpr double insp_comp = 2;
        static constexpr double fab_diff = 1;
        static constexpr double mach_diff = 4;
        static constexpr double insp_diff = 0.5;
        static constexpr double work_per_hour = 85;

        vector_double::size_type get_nec() const;
        vector_double::size_type get_nic() const;
        vector_double fitness(const vector_double &x, std::unordered_map<std::string,double> *results_ptr = nullptr) const;
        std::pair<vector_double, vector_double> get_bounds() const;
    private:
        bool aft_fan_ = false;
        double min_isp_ = 4750.;
    public:
        double compute_u_a(double m_dot,
                        double rho_t,
                        double T_t,
                        double u_th,
                        double gam,
                        double A) const;
        bool invalid_ret(vector_double& x) const;
        double is_cordier(double sigma, double delta, double max_sigma = 2.5) const;
        double cordier(double sigma) const;
        std::vector<double> compute_contour_val(double T_4, double OPR, double spec_speed_C=0.4) const;
};

#endif
