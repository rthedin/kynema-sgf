#include "src/equation_systems/icns/source_terms/EBDragForcing.H"
#include "src/utilities/constants.H"
#include "AMReX_Gpu.H"
#include "AMReX_ParmParse.H"
#include "AMReX_ParReduce.H"
#include "AMReX_REAL.H"

#include <iomanip>
#include <sstream>

using namespace amrex::literals;

namespace {

//! Sum over the wall faces of a cell of (kappa / ln(h / z0))^2 |u_t| / delta_d
//! for each velocity component: the wall sink of component m is -a[m] u_m.
//! Faces on a non-periodic domain boundary are left to the boundary condition.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE amrex::GpuArray<amrex::Real, 3> wall_rates(
    const int i,
    const int j,
    const int k,
    amrex::Array4<amrex::Real const> const& vel,
    amrex::Array4<amrex::Real const> const& blank,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& dx,
    const amrex::Real z0,
    const amrex::Real kappa,
    const amrex::Dim3& dlo,
    const amrex::Dim3& dhi,
    const amrex::GpuArray<int, AMREX_SPACEDIM>& periodic) noexcept
{
    namespace ew = kynema_sgf::pde::icns::ebdrag_wall;
    amrex::GpuArray<amrex::Real, 3> a{0.0_rt, 0.0_rt, 0.0_rt};
    const amrex::Real b_c = blank(i, j, k);
    if (b_c > 0.5_rt) {
        return a;
    }
    static_assert(AMREX_SPACEDIM == 3);
    const amrex::GpuArray<int, 3> idx{i, j, k};
    const amrex::GpuArray<int, 3> lo{dlo.x, dlo.y, dlo.z};
    const amrex::GpuArray<int, 3> hi{dhi.x, dhi.y, dhi.z};
    for (int d = 0; d < 3; ++d) {
        const int m1 = (d + 1) % 3;
        const int m2 = (d + 2) % 3;
        for (int s = -1; s <= 1; s += 2) {
            const int inb = idx[d] + s;
            if ((periodic[d] == 0) && ((inb < lo[d]) || (inb > hi[d]))) {
                continue;
            }
            const amrex::Real b_nb = blank(
                i + ((d == 0) ? s : 0), j + ((d == 1) ? s : 0),
                k + ((d == 2) ? s : 0));
            if (!ew::is_wall_face(b_c, b_nb)) {
                continue;
            }
            const amrex::Real h = ew::wall_distance(b_c, b_nb, dx[d]);
            const amrex::Real ut = std::sqrt(
                (vel(i, j, k, m1) * vel(i, j, k, m1)) +
                (vel(i, j, k, m2) * vel(i, j, k, m2)));
            const amrex::Real r =
                ew::wall_coefficient(h, z0, kappa, dx[d]) * ut;
            a[m1] += r;
            a[m2] += r;
        }
    }
    return a;
}

} // namespace

namespace kynema_sgf::pde::icns {

EBDragForcing::EBDragForcing(const CFDSim& sim)
    : m_time(sim.time())
    , m_sim(sim)
    , m_mesh(sim.mesh())
    , m_velocity(sim.repo().get_field("velocity"))
{
    amrex::ParmParse pp(identifier());
    // Input of the development branch that is not carried over
    if (pp.contains("bc_forcing_time_factor")) {
        amrex::Abort(
            "EBDragForcing.bc_forcing_time_factor is not an input; remove it "
            "(see the EBDragForcing documentation)");
    }
    pp.query("drag_coefficient", m_drag_coefficient);
    if (!(m_drag_coefficient >= 0.0_rt)) {
        amrex::Abort(
            "EBDragForcing.drag_coefficient must be >= 0, not " +
            std::to_string(m_drag_coefficient));
    }
    if (!sim.physics_manager().contains("EBDrag")) {
        amrex::Abort("EBDragForcing needs EBDrag in incflo.physics");
    }

    std::string wall_model{"none"};
    pp.query("wall_model", wall_model);
    if (wall_model == "none") {
        m_wall_model = WallModel::none;
    } else if (wall_model == "log_law") {
        m_wall_model = WallModel::log_law;
    } else {
        amrex::Abort(
            "EBDragForcing.wall_model must be none or log_law, not " +
            wall_model);
    }
    if (m_wall_model == WallModel::none) {
        if (pp.contains("wall_roughness_length")) {
            amrex::Abort(
                "EBDragForcing.wall_roughness_length is used only with "
                "EBDragForcing.wall_model = log_law");
        }
        return;
    }

    if (!pp.contains("wall_roughness_length")) {
        amrex::Abort(
            "EBDragForcing.wall_roughness_length must be set with "
            "EBDragForcing.wall_model = log_law");
    }
    pp.get("wall_roughness_length", m_wall_z0);
    // The wall distance h is at least delta / 4 on the finest level: z0 <
    // delta_min / 10 keeps h / z0 >= 2.5 and ln(h / z0) >= 0.92
    const auto& dx_fine = m_mesh.Geom(m_mesh.maxLevel()).CellSizeArray();
    const amrex::Real dx_min =
        amrex::min(dx_fine[0], amrex::min(dx_fine[1], dx_fine[2]));
    if (!(m_wall_z0 > 0.0_rt) || !(m_wall_z0 < 0.1_rt * dx_min)) {
        std::ostringstream msg;
        msg << std::setprecision(8)
            << "EBDragForcing.wall_roughness_length must be > 0 and < 0.1 "
               "times the smallest cell size of level amr.max_level ("
            << 0.1_rt * dx_min << " m), not " << m_wall_z0;
        amrex::Abort(msg.str());
    }
    amrex::ParmParse pp_abl("ABL");
    pp_abl.query("kappa", m_kappa);
    if (!(m_kappa > 0.0_rt)) {
        amrex::Abort(
            "EBDragForcing: ABL.kappa must be > 0, not " +
            std::to_string(m_kappa));
    }
    amrex::Print() << "EBDragForcing: log-law wall model, z0 = " << m_wall_z0
                   << " m, kappa = " << m_kappa << "\n";
}

EBDragForcing::~EBDragForcing() = default;

amrex::Real
EBDragForcing::max_rate(const int lev, const FieldState fstate) const
{
    const auto& vel_mf = m_velocity.state(field_impl::dof_state(fstate))(lev);
    const auto& vel_arrs = vel_mf.const_arrays();
    const auto& blank_arrs =
        m_sim.repo().get_field("eb_blank")(lev).const_arrays();
    const auto& geom = m_mesh.Geom(lev);
    const auto& dx = geom.CellSizeArray();
    const amrex::Real Cd = m_drag_coefficient / dx[2];
    const amrex::Real z0 = m_wall_z0;
    const amrex::Real kappa = m_kappa;
    const auto dlo = amrex::lbound(geom.Domain());
    const auto dhi = amrex::ubound(geom.Domain());
    const amrex::GpuArray<int, AMREX_SPACEDIM> periodic{
        static_cast<int>(geom.isPeriodic(0)),
        static_cast<int>(geom.isPeriodic(1)),
        static_cast<int>(geom.isPeriodic(2))};
    amrex::Real rate = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpMax>{}, amrex::TypeList<amrex::Real>{},
        vel_mf, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Real> {
            const auto a = wall_rates(
                i, j, k, vel_arrs[nbx], blank_arrs[nbx], dx, z0, kappa, dlo,
                dhi, periodic);
            // With the wall model the drag acts where b > 1/2. The wall sink
            // a |u| u has the linearized rate 2 a |u|.
            const amrex::Real b = blank_arrs[nbx](i, j, k);
            return {
                ((b > 0.5_rt) ? Cd * b : 0.0_rt) +
                (2.0_rt * amrex::max(a[0], amrex::max(a[1], a[2])))};
        });
    amrex::ParallelDescriptor::ReduceRealMax(rate);
    return rate;
}

void EBDragForcing::operator()(
    const int lev, const FieldState fstate, amrex::MultiFab& src_term) const
{
    if (!m_sim.repo().field_exists("eb_blank")) {
        amrex::Abort("EBDragForcing needs the eb_blank field of EBDrag");
    }
    const auto& vel_arrs =
        m_velocity.state(field_impl::dof_state(fstate))(lev).const_arrays();
    const auto& blank_arrs =
        m_sim.repo().get_field("eb_blank")(lev).const_arrays();
    const auto& src_arrs = src_term.arrays();

    const auto& dx = m_mesh.Geom(lev).CellSizeArray();
    const amrex::Real Cd = m_drag_coefficient / dx[2];
    const amrex::Real cd_max = 1000.0_rt / dx[2];
    // The largest rate C |u| is Cd: the explicit update is unstable at
    // Cd dt >= 2
    const amrex::Real dt = m_time.delta_t();
    if (Cd * dt >= 2.0_rt) {
        amrex::Abort(
            "EBDragForcing: drag_coefficient / dz * dt = " +
            std::to_string(Cd * dt) + " on level " + std::to_string(lev) +
            "; the explicit drag is unstable at 2 or more. Reduce "
            "EBDragForcing.drag_coefficient or the time step");
    }

    // With the wall model the log-law stress stands for the body in the
    // mostly-fluid cells (b <= 1/2), and the drag acts only where b > 1/2.
    // Without it, b_drag = b in every cell.
    const bool wall_cells_drag_free = (m_wall_model != WallModel::none);
    amrex::ParallelFor(
        src_term, amrex::IntVect(0), AMREX_SPACEDIM,
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k, int n) noexcept {
            const auto& vel = vel_arrs[nbx];
            const amrex::Real b = blank_arrs[nbx](i, j, k);
            const amrex::Real b_drag =
                (wall_cells_drag_free && (b <= 0.5_rt)) ? 0.0_rt : b;
            const amrex::Real m = std::sqrt(
                (vel(i, j, k, 0) * vel(i, j, k, 0)) +
                (vel(i, j, k, 1) * vel(i, j, k, 1)) +
                (vel(i, j, k, 2) * vel(i, j, k, 2)));
            const amrex::Real CdM = amrex::min<amrex::Real>(
                Cd / (m + kynema_sgf::constants::EPS), cd_max);
            src_arrs[nbx](i, j, k, n) -= CdM * m * vel(i, j, k, n) * b_drag;
        });

    if (m_wall_model == WallModel::none) {
        return;
    }

    // The drag and the wall stress act on the same cells: their rates add
    const amrex::Real rate = max_rate(lev, fstate);
    if (rate * dt >= 2.0_rt) {
        amrex::Abort(
            "EBDragForcing: (drag_coefficient / dz) b + 2 x log-law wall rate, "
            "times dt, = " +
            std::to_string(rate * dt) + " on level " + std::to_string(lev) +
            " with EBDragForcing.wall_model = log_law; the explicit update is "
            "unstable at 2 or more. Reduce the time step");
    }

    const auto& geom = m_mesh.Geom(lev);
    const amrex::Real z0 = m_wall_z0;
    const amrex::Real kappa = m_kappa;
    const auto dlo = amrex::lbound(geom.Domain());
    const auto dhi = amrex::ubound(geom.Domain());
    const amrex::GpuArray<int, AMREX_SPACEDIM> periodic{
        static_cast<int>(geom.isPeriodic(0)),
        static_cast<int>(geom.isPeriodic(1)),
        static_cast<int>(geom.isPeriodic(2))};
    amrex::ParallelFor(
        src_term, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
            const auto& vel = vel_arrs[nbx];
            const auto a = wall_rates(
                i, j, k, vel, blank_arrs[nbx], dx, z0, kappa, dlo, dhi,
                periodic);
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                src_arrs[nbx](i, j, k, n) -= a[n] * vel(i, j, k, n);
            }
        });
}

} // namespace kynema_sgf::pde::icns
