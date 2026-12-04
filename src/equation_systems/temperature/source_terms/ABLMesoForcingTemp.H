#ifndef ABLMESOFORCINGTEMP_H
#define ABLMESOFORCINGTEMP_H

#include <memory>
#include "src/core/FieldRepo.H"
#include "src/equation_systems/temperature/TemperatureSource.H"
#include "src/core/SimTime.H"
#include "src/utilities/FieldPlaneAveraging.H"
#include "src/utilities/ncutils/nc_interface.H"
#include "src/wind_energy/ABLMesoscaleForcing.H"
#include "src/wind_energy/ABLMesoscaleInput.H"
#include "AMReX_REAL.H"

namespace kynema_sgf::pde::temperature {

class ABLMesoForcingTemp
    : public ABLMesoscaleForcing
    , public TemperatureSource::Register<ABLMesoForcingTemp>
{
public:
    static std::string identifier() { return "ABLMesoForcingTemp"; }

    explicit ABLMesoForcingTemp(const CFDSim& sim);

    ~ABLMesoForcingTemp() override;

    void operator()(
        int lev, FieldState fstate, amrex::MultiFab& src_term) const override;

    void mean_temperature_init(const ABLMesoscaleInput& ncfile);

    void mean_temperature_init(
        const FieldPlaneAveraging& tavg, const ABLMesoscaleInput& ncfile);

    amrex::Real
    mean_temperature_heights(std::unique_ptr<ABLMesoscaleInput> const& ncfile);

    amrex::Real mean_temperature_heights(
        const FieldPlaneAveraging& tavg,
        std::unique_ptr<ABLMesoscaleInput> const& ncfile);

    amrex::Vector<amrex::Real>& theta_error() { return m_err_Theta; }

private:
    // these are inputs
    amrex::Gpu::DeviceVector<amrex::Real> m_meso_ht;
    amrex::Gpu::DeviceVector<amrex::Real> m_meso_theta_vals;

    // this is the instantaneous planar average (at Kynema-SGF levels)
    amrex::Gpu::DeviceVector<amrex::Real> m_theta_ht;

    // this specifies the source term
    amrex::Gpu::DeviceVector<amrex::Real> m_error_meso_avg_theta;

    amrex::Vector<amrex::Real> m_err_Theta;

    // this should be m_ind_polyOrder+1 (currently, cubic polynomial is assumed)
    amrex::Array<amrex::Real, 4> m_poly_coeff_theta;

    //! Optional lower cut of the temperature forcing: the forcing profile is
    //! multiplied by a weight that is 0 below forcing_lower_height - 0.5 *
    //! forcing_lower_thickness, 1 above forcing_lower_height + 0.5 *
    //! forcing_lower_thickness, and ramps between them (linear or cosine)
    bool m_lower_cut{false};
    amrex::Real m_lower_height{0.0};
    amrex::Real m_lower_thickness{0.0};
    std::string m_lower_shape{"linear"};
    amrex::Vector<amrex::Real> m_lower_weight;

    //! Weight of the lower cut at height z
    amrex::Real lower_cut_weight(amrex::Real z) const;
};

} // namespace kynema_sgf::pde::temperature

#endif
