#include "src/equation_systems/temperature/source_terms/DragTempForcing.H"
#include "src/utilities/IOManager.H"
#include "src/transport_models/TransportModel.H"
#include "src/physics/TerrainDrag.H"
#include "AMReX_ParmParse.H"
#include "AMReX_Gpu.H"
#include "AMReX_Random.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf::pde::temperature {

DragTempForcing::DragTempForcing(const CFDSim& sim)
    : m_time(sim.time())
    , m_sim(sim)
    , m_mesh(sim.mesh())
    , m_velocity(sim.repo().get_field("velocity"))
    , m_temperature(sim.repo().get_field("temperature"))
{
    amrex::ParmParse pp("DragTempForcing");
    pp.query("drag_coefficient", m_drag_coefficient);
    pp.query("soil_temperature", m_soil_temperature);
    pp.query("bc_forcing_time_factor", m_forcing_time_factor);
    // On with TerrainDrag.wall_treatment = improved, and can be set on its
    // own
    m_blank_follow_fluid = terraindrag::improved_wall_treatment();
    pp.query("blank_follow_fluid", m_blank_follow_fluid);
    m_side_wall = diffusion::terrain_side_wall_treatment();
    // log_law drives the side walls toward the soil temperature also when
    // blank_follow_fluid leaves it unused for the blanked cells: no default
    if ((m_side_wall == diffusion::TerrainSideWall::log_law) &&
        !pp.contains("soil_temperature")) {
        amrex::Abort(
            "DragTempForcing.side_wall_treatment = log_law needs "
            "DragTempForcing.soil_temperature");
    }
    if (m_side_wall != diffusion::TerrainSideWall::open) {
        // Blanking from ocean waves: the side faces are water surfaces
        if (sim.physics_manager().contains("OceanWaves")) {
            amrex::Abort(
                "DragTempForcing.side_wall_treatment other than open is not "
                "available with OceanWaves");
        }
        // The wall distance dx_n / 2 is taken on the computational mesh
        if ((m_side_wall == diffusion::TerrainSideWall::log_law) &&
            sim.has_mesh_mapping()) {
            amrex::Abort(
                "DragTempForcing.side_wall_treatment = log_law is not "
                "available with mesh mapping");
        }
    }
    m_stability = surface_stability::parse(
        identifier(), sim.transport_model().reference_temperature());
}

DragTempForcing::~DragTempForcing() = default;

void DragTempForcing::operator()(
    const int lev, const FieldState fstate, amrex::MultiFab& src_term) const
{
    const auto& vel_arrs =
        m_velocity.state(field_impl::dof_state(fstate))(lev).const_arrays();
    const auto& temperature_arrs =
        m_temperature.state(field_impl::dof_state(fstate))(lev).const_arrays();
    const bool is_terrain =
        this->m_sim.repo().int_field_exists("terrain_blank");
    if (!is_terrain) {
        amrex::Abort("Need terrain blanking variable to use this source term");
    }
    const auto& blank_arrs =
        this->m_sim.repo().get_int_field("terrain_blank")(lev).const_arrays();
    const auto& drag_arrs =
        this->m_sim.repo().get_int_field("terrain_drag")(lev).const_arrays();
    const auto& terrainz0_arrs =
        this->m_sim.repo().get_field("terrainz0")(lev).const_arrays();
    const auto& geom = m_mesh.Geom(lev);
    const auto& dx = geom.CellSizeArray();
    const amrex::Real drag_coefficient = m_drag_coefficient / dx[2];
    // With the Obukhov-length input the stability corrections are the same in
    // every cell; with the other inputs they are solved per terrain-drag cell
    auto stability = m_stability;
    surface_stability::update(stability, m_time.current_time());
    const bool local_stability = stability.is_local();
    const amrex::Real gravity_mod = stability.gravity;
    const amrex::Real kappa = stability.kappa;
    const amrex::Real z0_min = 1.0e-4_rt;
    const amrex::Real monin_obukhov_length = stability.obukhov_len;
    const auto& dt = m_time.delta_t();
    const amrex::Real psi_m = stability.non_neutral
                                  ? surface_stability::psi_m(
                                        1.5_rt * dx[2] / monin_obukhov_length,
                                        stability.beta_m, stability.gamma_m)
                                  : 0.0_rt;
    const amrex::Real psi_h_neighbour =
        stability.non_neutral ? surface_stability::psi_h(
                                    1.5_rt * dx[2] / monin_obukhov_length,
                                    stability.beta_h, stability.gamma_h)
                              : 0.0_rt;
    const amrex::Real psi_h_cell =
        stability.non_neutral ? surface_stability::psi_h(
                                    0.5_rt * dx[2] / monin_obukhov_length,
                                    stability.beta_h, stability.gamma_h)
                              : 0.0_rt;
    const auto tiny = std::numeric_limits<amrex::Real>::epsilon();
    const amrex::Real cd_max = 10.0_rt;
    const amrex::Real T0 = m_soil_temperature;
    const amrex::Real time_factor = m_forcing_time_factor;

    auto const& src_arrs = src_term.arrays();

    amrex::ParallelFor(
        src_term, amrex::IntVect(0), 1,
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k, int) {
            const auto& vel = vel_arrs[nbx];
            const auto& temperature = temperature_arrs[nbx];
            const auto& blank = blank_arrs[nbx];
            const auto& drag = drag_arrs[nbx];
            const auto& terrainz0 = terrainz0_arrs[nbx];

            const amrex::Real z0 =
                amrex::max<amrex::Real>(terrainz0(i, j, k), z0_min);
            const amrex::Real ux1 = vel(i, j, k, 0);
            const amrex::Real uy1 = vel(i, j, k, 1);
            const amrex::Real uz1 = vel(i, j, k, 2);
            const amrex::Real theta = temperature(i, j, k, 0);
            const amrex::Real theta2 = temperature(i, j, k + 1, 0);
            amrex::Real tTarget = theta;
            if (local_stability && drag(i, j, k) == 1) {
                // Solve the surface layer from the cell above at 1.5 dz and
                // evaluate the profile at the cell centre
                const amrex::Real ux2 = vel(i, j, k + 1, 0);
                const amrex::Real uy2 = vel(i, j, k + 1, 1);
                const auto sl = surface_stability::solve(
                    stability, std::sqrt((ux2 * ux2) + (uy2 * uy2)), theta2,
                    1.5_rt * dx[2], z0);
                tTarget = surface_stability::theta_at(
                    stability, sl, 0.5_rt * dx[2], z0);
            } else if (!local_stability) {
                // The log law is evaluated at 1.5 dz on purpose: the
                // log-law height 0.5 dz of the terrain cell is affected by
                // the terrain forcing
                const amrex::Real wspd = std::sqrt((ux1 * ux1) + (uy1 * uy1));
                const amrex::Real ustar =
                    wspd * kappa / (std::log(1.5_rt * dx[2] / z0) - psi_m);
                const amrex::Real thetastar =
                    theta * ustar * ustar /
                    (kappa * gravity_mod * monin_obukhov_length);
                const amrex::Real surf_temp =
                    theta2 -
                    (thetastar / kappa *
                     (std::log(1.5_rt * dx[2] / z0) - psi_h_neighbour));
                tTarget =
                    surf_temp + (thetastar / kappa *
                                 (std::log(0.5_rt * dx[2] / z0) - psi_h_cell));
            }
            const amrex::Real bc_forcing_t =
                -(tTarget - theta) / (time_factor * dt);
            const amrex::Real m =
                std::sqrt((ux1 * ux1) + (uy1 * uy1) + (uz1 * uz1));
            const amrex::Real Cd = amrex::min<amrex::Real>(
                drag_coefficient / (m + tiny), cd_max / dx[2]);
            src_arrs[nbx](i, j, k, 0) -=
                ((Cd * (theta - T0) * blank(i, j, k, 0)) +
                 (bc_forcing_t * drag(i, j, k)));
        });

    if (m_blank_follow_fluid) {
        blank_follow_fluid(lev, fstate, src_term);
    }
    if (m_side_wall == diffusion::TerrainSideWall::log_law) {
        side_wall_log_law(lev, fstate, src_term);
    }
}

// DragTempForcing.blank_follow_fluid: operator() relaxes the blanked cells
//  toward the soil temperature T0 at the rate C_d. Held at T0 under air of
//  another temperature, the blanked column conducts heat through its top face
//  into the drag cell and the cells beside it, a surface flux on top of the
//  one the drag-cell forcing sets. Here the blanked cells relax instead toward
//  the temperature of the cell above them, so that no gradient forms across
//  the blanked face, with the relaxation integrated exactly over the step:
//      S = -C_e (theta_k - theta_{k+1}),   C_e = (1 - exp(-C_d dt)) / dt,
//      C_d = min(drag_coefficient / (dz |u|), 10 / dz).
//  The explicit rate C_d reaches 2 per step at dz = 5 m and dt = 1 s, and the
//  coupled blanked column then grows without bound. The soil term that
//  operator() applied is removed first; the drag cells are not changed.
void DragTempForcing::blank_follow_fluid(
    const int lev, const FieldState fstate, amrex::MultiFab& src_term) const
{
    const auto& vel_arrs =
        m_velocity.state(field_impl::dof_state(fstate))(lev).const_arrays();
    const auto& temperature_arrs =
        m_temperature.state(field_impl::dof_state(fstate))(lev).const_arrays();
    const auto& blank_arrs =
        this->m_sim.repo().get_int_field("terrain_blank")(lev).const_arrays();
    const auto& dx = m_mesh.Geom(lev).CellSizeArray();
    const amrex::Real drag_coefficient = m_drag_coefficient / dx[2];
    const amrex::Real cd_max = 10.0_rt;
    const amrex::Real T0 = m_soil_temperature;
    const amrex::Real dt = m_time.delta_t();
    const auto tiny = std::numeric_limits<amrex::Real>::epsilon();
    auto const& src_arrs = src_term.arrays();
    amrex::ParallelFor(
        src_term, [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
            if (blank_arrs[nbx](i, j, k) != 1) {
                return;
            }
            const auto& vel = vel_arrs[nbx];
            const auto& temperature = temperature_arrs[nbx];
            const amrex::Real m = std::sqrt(
                (vel(i, j, k, 0) * vel(i, j, k, 0)) +
                (vel(i, j, k, 1) * vel(i, j, k, 1)) +
                (vel(i, j, k, 2) * vel(i, j, k, 2)));
            const amrex::Real Cd = amrex::min<amrex::Real>(
                drag_coefficient / (m + tiny), cd_max / dx[2]);
            const amrex::Real C_follow = (1.0_rt - std::exp(-Cd * dt)) / dt;
            const amrex::Real theta = temperature(i, j, k);
            src_arrs[nbx](i, j, k) +=
                (Cd * (theta - T0)) -
                (C_follow * (theta - temperature(i, j, k + 1)));
        });
}

// DragTempForcing.side_wall_treatment = log_law: the diffusion operator
//  closes the x and y faces between fluid and blanked cells, and the heat flux
//  through each such wall is given by the neutral log law at the wall
//  distance d = dx_n / 2 of the fluid cell centre, with the velocity parallel
//  to the wall U_p (the two other components):
//      u* = kappa U_p / ln(d / z0),   q = kappa u* (T_s - theta) / ln(d / z0),
//  with z0 = terrainz0 floored at 1e-4 m (also used for heat) and ln(d / z0)
//  floored at 1. Spread over the cell, q / dx_n, the walls of a cell give the
//  rate R = sum_walls kappa^2 U_p / (ln(d / z0)^2 dx_n), and the relaxation
//  toward T_s = soil_temperature is integrated exactly over the step:
//      S = (1 - exp(-R dt)) / dt (T_s - theta).
//  No stability correction: the Monin-Obukhov functions are for a wall normal
//  to gravity. Faces on a non-periodic domain boundary are not walls.
void DragTempForcing::side_wall_log_law(
    const int lev, const FieldState fstate, amrex::MultiFab& src_term) const
{
    const auto& geom = m_mesh.Geom(lev);
    const amrex::iMultiFab bl = diffusion::periodic_terrain_blank(
        m_sim.repo().get_int_field("terrain_blank")(lev), geom);
    const auto& blank_arrs = bl.const_arrays();
    const auto& vel_arrs =
        m_velocity.state(field_impl::dof_state(fstate))(lev).const_arrays();
    const auto& temperature_arrs =
        m_temperature.state(field_impl::dof_state(fstate))(lev).const_arrays();
    const auto& terrainz0_arrs =
        m_sim.repo().get_field("terrainz0")(lev).const_arrays();
    const auto& dx = geom.CellSizeArray();
    const amrex::Box& domain = geom.Domain();
    const amrex::GpuArray<int, 2> dlo{domain.smallEnd(0), domain.smallEnd(1)};
    const amrex::GpuArray<int, 2> dhi{domain.bigEnd(0), domain.bigEnd(1)};
    const amrex::GpuArray<bool, 2> periodic{
        geom.isPeriodic(0), geom.isPeriodic(1)};
    const amrex::Real kappa = m_stability.kappa;
    const amrex::Real z0_min = 1.0e-4_rt;
    const amrex::Real T0 = m_soil_temperature;
    const amrex::Real dt = m_time.delta_t();
    auto const& src_arrs = src_term.arrays();
    amrex::ParallelFor(
        src_term, [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
            const auto& blank = blank_arrs[nbx];
            if (blank(i, j, k) != 0) {
                return;
            }
            const auto& vel = vel_arrs[nbx];
            const amrex::IntVect iv(i, j, k);
            const amrex::Real z0 =
                amrex::max<amrex::Real>(terrainz0_arrs[nbx](i, j, k), z0_min);
            amrex::Real rate = 0.0_rt;
            for (int dir = 0; dir < 2; ++dir) {
                // Velocity parallel to a wall normal to dir
                const int other = 1 - dir;
                const amrex::Real up = std::sqrt(
                    (vel(i, j, k, other) * vel(i, j, k, other)) +
                    (vel(i, j, k, 2) * vel(i, j, k, 2)));
                const amrex::Real lnr = amrex::max<amrex::Real>(
                    std::log(0.5_rt * dx[dir] / z0), 1.0_rt);
                const amrex::Real r_wall =
                    kappa * kappa * up / (lnr * lnr * dx[dir]);
                const amrex::IntVect ed =
                    amrex::IntVect::TheDimensionVector(dir);
                // Low side: wall unless on a non-periodic domain face
                if ((periodic[dir] || (iv[dir] > dlo[dir])) &&
                    (blank(iv - ed) == 1)) {
                    rate += r_wall;
                }
                if ((periodic[dir] || (iv[dir] < dhi[dir])) &&
                    (blank(iv + ed) == 1)) {
                    rate += r_wall;
                }
            }
            if (rate > 0.0_rt) {
                const amrex::Real theta = temperature_arrs[nbx](i, j, k);
                src_arrs[nbx](i, j, k) +=
                    (1.0_rt - std::exp(-rate * dt)) / dt * (T0 - theta);
            }
        });
    // bl is freed on return
    amrex::Gpu::streamSynchronize();
}

} // namespace kynema_sgf::pde::temperature
