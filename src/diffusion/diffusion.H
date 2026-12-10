#ifndef DIFFUSION_H
#define DIFFUSION_H

#include "AMReX_MLMG.H"
#include "src/core/FieldRepo.H"

namespace diffusion {

amrex::Vector<amrex::Array<amrex::LinOpBCType, AMREX_SPACEDIM>>
get_diffuse_tensor_bc(
    kynema_sgf::Field& velocity, amrex::Orientation::Side side);

amrex::Array<amrex::LinOpBCType, AMREX_SPACEDIM>
get_diffuse_scalar_bc(kynema_sgf::Field& scalar, amrex::Orientation::Side side);

amrex::Array<amrex::MultiFab, AMREX_SPACEDIM> average_velocity_eta_to_faces(
    const amrex::Geometry& geom, amrex::MultiFab const& cc_eta);

void fixup_eta_on_domain_faces(
    const amrex::Geometry& geom,
    amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>& fc,
    amrex::MultiFab const& cc);

void viscosity_to_uniform_space(
    amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>& b,
    const kynema_sgf::FieldRepo& repo,
    int lev);

//! Treatment of the vertical walls of the TerrainDrag blanked cells in the
//! temperature equation, ``DragTempForcing.side_wall_treatment``
enum class TerrainSideWall {
    open,      //!< resolved diffusion through the wall faces (default)
    adiabatic, //!< no heat flux through the wall faces
    log_law    //!< wall faces closed, neutral log-law heat flux instead
};

/** Read ``DragTempForcing.side_wall_treatment``: ``open`` (default),
 *  ``adiabatic`` or ``log_law``. Any other value aborts.
 */
TerrainSideWall terrain_side_wall_treatment();

/** Whether the x and y faces between fluid and blanked cells are closed in
 *  the diffusion operator of a scalar equation.
 *
 *  True for the temperature equation when
 *  ``DragTempForcing.side_wall_treatment`` is not ``open``. Aborts when it is
 *  not ``open`` without the TerrainDrag blanking (``terrain_blank``) or
 *  without ``DragTempForcing`` in ``Temperature.source_terms``.
 *
 *  @param repo Field repository of the equation
 *  @param field_name Name of the transported scalar
 */
bool close_terrain_side_walls(
    const kynema_sgf::FieldRepo& repo, const std::string& field_name);

/** Copy of ``terrain_blank`` with one ghost cell whose periodic ghosts hold
 *  the periodic image, so that both sides of a periodic seam see the same
 *  pair of cells (TerrainDrag computes the ghost cells from the terrain file,
 *  not from the periodic image).
 */
amrex::iMultiFab periodic_terrain_blank(
    const amrex::iMultiFab& blank, const amrex::Geometry& geom);

/** Close the x and y faces between a fluid and a blanked cell.
 *
 *  Sets the face diffusion coefficient to zero on every x and y face whose
 *  two cells differ in ``terrain_blank``, so that no diffusive flux crosses
 *  the vertical walls of the blanked cells. The z faces are not changed.
 *  Faces on a non-periodic domain boundary are not changed.
 *
 *  @param b Face diffusion coefficients of one level
 *  @param geom Geometry of the level
 *  @param blank ``terrain_blank`` of the level, with at least one ghost cell
 */
void close_terrain_side_faces(
    amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>& b,
    const amrex::Geometry& geom,
    const amrex::iMultiFab& blank);

} // namespace diffusion

#endif /* DIFFUSION_H */
