#ifndef EBDRAGFORCING_H
#define EBDRAGFORCING_H

#include "src/equation_systems/icns/MomentumSource.H"
#include "src/core/SimTime.H"
#include "src/CFDSim.H"
#include "AMReX_REAL.H"

#include <cmath>
#include <cstdint>

using namespace amrex::literals;

namespace kynema_sgf::pde::icns {

namespace ebdrag_wall {

/** Is the face between a cell and its face neighbour a body surface?
 *
 *  It is when the cell is mostly fluid and the neighbour mostly solid:
 *  b_c <= 1/2 < b_nb. Along a grid line through a planar wall the solid
 *  fraction crosses 1/2 once, so each wall is found in one cell per line.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
is_wall_face(const amrex::Real b_c, const amrex::Real b_nb) noexcept
{
    return (b_c <= 0.5_rt) && (b_nb > 0.5_rt);
}

/** Distance from the body surface to the fluid centroid of the cell
 *
 *  For a planar surface parallel to the face, with the solid on the side of
 *  the neighbour,
 *
 *      h = ((1 - b_c) / 2 + (1 - b_nb)) delta,
 *
 *  delta the cell size normal to the face. On a wall face h lies in
 *  [delta / 4, delta): delta / 2 when the surface is on the face.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real wall_distance(
    const amrex::Real b_c,
    const amrex::Real b_nb,
    const amrex::Real delta) noexcept
{
    return ((0.5_rt * (1.0_rt - b_c)) + (1.0_rt - b_nb)) * delta;
}

/** Log-law rate coefficient of one wall face, (kappa / ln(h / z0))^2 / delta
 *
 *  The kinematic surface stress is u*^2 = (kappa |u_t| / ln(h / z0))^2. Spread
 *  over the cell, whose face area over volume is 1 / delta, it gives the sink
 *  -(kappa / ln(h / z0))^2 |u_t| u_t / delta (m/s^2).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real wall_coefficient(
    const amrex::Real h,
    const amrex::Real z0,
    const amrex::Real kappa,
    const amrex::Real delta) noexcept
{
    const amrex::Real r = kappa / std::log(h / z0);
    return r * r / delta;
}

} // namespace ebdrag_wall

/** Drag that brings the velocity to rest inside an EBDrag body
 *
 *  \ingroup icns_src
 *
 *  For each component n,
 *
 *      S_n = -C |u| u_n b,   C = min(C_d / (dz |u|), 1000 / dz),
 *
 *  with C_d = `EBDragForcing.drag_coefficient` and b the solid fraction
 *  `eb_blank` of EBDrag. Away from rest this is the linear relaxation
 *  S_n = -(C_d / dz) u_n b. The form is that of the blanked-cell drag of
 *  DragForcing.
 *
 *  With `EBDragForcing.wall_model = log_law`, each cell with a wall face (see
 *  ebdrag_wall::is_wall_face) in direction d also gets the log-law surface
 *  stress on its components tangential to that face:
 *
 *      S_m -= (kappa / ln(h / z0))^2 |u_t| u_m / delta_d,   m != d,
 *
 *  with u_t the velocity tangential to the face, h the distance of
 *  ebdrag_wall::wall_distance, z0 = `EBDragForcing.wall_roughness_length` and
 *  kappa = `ABL.kappa`. The stresses of the faces of a cell add. With the wall
 *  model the drag acts only in the mostly-solid cells (b > 1/2): in the
 *  mostly-fluid cells the log-law stress stands for the body.
 *
 *  The source is explicit: u decays by the factor 1 - lambda dt per step, with
 *  lambda = C_d / dz inside a body. The run aborts when (C_d / dz) dt >= 2,
 *  where that factor is <= -1 and u grows without bound. With the wall model
 *  it also aborts when, in any cell, the drag rate (C_d / dz) b (b > 1/2) plus
 *  the linearized wall rate 2 sum_faces (kappa / ln(h / z0))^2 |u_t| / delta_d,
 *  times dt, is >= 2.
 */
class EBDragForcing : public MomentumSource::Register<EBDragForcing>
{
public:
    static std::string identifier() { return "EBDragForcing"; }

    explicit EBDragForcing(const CFDSim& sim);

    ~EBDragForcing() override;

    void operator()(
        int lev, FieldState fstate, amrex::MultiFab& src_term) const override;

    //! Largest explicit rate over the cells of a level (1/s), for the
    //! stability check of the wall model: (C_d / dz) b where b > 1/2, plus
    //! twice the largest wall rate of the cell
    [[nodiscard]] amrex::Real max_rate(int lev, FieldState fstate) const;

    enum class WallModel : std::uint8_t { none, log_law };

private:
    const SimTime& m_time;
    const CFDSim& m_sim;
    const amrex::AmrCore& m_mesh;
    const Field& m_velocity;
    amrex::Real m_drag_coefficient{10.0_rt};

    WallModel m_wall_model{WallModel::none};
    //! Roughness length z0 of the body surfaces (m), required with log_law
    amrex::Real m_wall_z0{0.0_rt};
    //! von Karman constant, ABL.kappa
    amrex::Real m_kappa{0.41_rt};
};

} // namespace kynema_sgf::pde::icns

#endif
