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

//! Treatment of the vertical walls of the TerrainDrag blanked cells:
//! ``DragTempForcing.side_wall_treatment`` (temperature) and
//! ``DragForcing.side_wall_treatment`` (momentum, open or log_law)
enum class TerrainSideWall {
    open,      //!< resolved diffusion through the wall faces (default)
    adiabatic, //!< no heat flux through the wall faces (temperature only)
    log_law    //!< wall faces closed, neutral log-law flux instead
};

/** Read ``DragTempForcing.side_wall_treatment``: ``open`` (default),
 *  ``adiabatic`` or ``log_law``. Any other value aborts.
 */
TerrainSideWall terrain_side_wall_treatment();

/** Read ``DragForcing.side_wall_treatment``: ``open`` (default) or
 *  ``log_law``. Any other value aborts.
 */
TerrainSideWall terrain_side_wall_momentum_treatment();

//! Whether either side-wall treatment is not ``open``
bool terrain_side_walls_needed();

//! Name of the copy of ``terrain_blank`` whose ghost cells hold the periodic
//! image; TerrainDrag declares and fills it when terrain_side_walls_needed()
inline constexpr const char* terrain_blank_periodic_name =
    "terrain_blank_periodic";

/** Whether the x and y faces between fluid and blanked cells are closed in
 *  the diffusion operator of an equation.
 *
 *  True for the temperature equation when
 *  ``DragTempForcing.side_wall_treatment`` is not ``open``, and for the
 *  momentum equation when ``DragForcing.side_wall_treatment = log_law``.
 *  Aborts in these cases without the TerrainDrag blanking or without
 *  ``DragTempForcing`` in ``Temperature.source_terms`` (temperature) or
 *  ``DragForcing`` in ``ICNS.source_terms`` (momentum).
 *
 *  @param repo Field repository of the equation
 *  @param field_name Name of the transported field
 */
bool close_terrain_side_walls(
    const kynema_sgf::FieldRepo& repo, const std::string& field_name);

/** Copy ``terrain_blank`` into ``periodic`` and fill its periodic ghost
 *  cells, so that both sides of a periodic seam see the same pair of cells
 *  (TerrainDrag computes the ghost cells of ``terrain_blank`` from the
 *  terrain file, not from the periodic image).
 */
void fill_terrain_blank_periodic(
    const amrex::iMultiFab& blank,
    amrex::iMultiFab& periodic,
    const amrex::Geometry& geom);

/** Close the x and y faces between a fluid and a blanked cell.
 *
 *  Sets the face diffusion coefficient to zero on every x and y face whose
 *  two cells differ in the blanking, so that no diffusive flux crosses the
 *  vertical walls of the blanked cells. The z faces are not changed. Faces
 *  on a non-periodic domain boundary are not changed.
 *
 *  @param b Face diffusion coefficients of one level
 *  @param geom Geometry of the level
 *  @param blank ``terrain_blank_periodic`` of the level
 */
void close_terrain_side_faces(
    amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>& b,
    const amrex::Geometry& geom,
    const amrex::iMultiFab& blank);

/** Close the side faces of one level when ``close`` is true: reads
 *  ``terrain_blank_periodic`` from the repository.
 */
void close_terrain_side_faces(
    amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>& b,
    const kynema_sgf::FieldRepo& repo,
    int lev);

} // namespace diffusion

#endif /* DIFFUSION_H */
