#include "ks_test_utils/MeshTest.H"
#include "ks_test_utils/test_utils.H"
#include "src/physics/TerrainDrag.H"
#include "src/equation_systems/temperature/source_terms/DragTempForcing.H"
#include "src/equation_systems/PDEBase.H"
#include "AMReX_ParmParse.H"
#include "AMReX_REAL.H"

#include <cmath>
#include <fstream>

using namespace amrex::literals;

namespace {

/** Two walls of height h on flat ground, periodic in x: x in [0, 4]
 *  (cells i = 0, 1) and x in [16, 20] (cells i = 8, 9), with dx = 2. With
 *  dz = 1 and h = 4 the cells k = 0 ... 3 of these columns are blanked. The
 *  wall at x = 0 sits on the periodic seam: its west face is the face between
 *  the cells i = 15 and i = 0. TerrainDrag computes the ghost cell i = -1 from
 *  the terrain file (blanked: the file is clamped at x = 0), not from the
 *  periodic image i = 15 (fluid).
 */
void write_side_wall_terrain(const std::string& fname, const amrex::Real h)
{
    std::ofstream os(fname);
    const amrex::Real xs[] = {0.0_rt,  4.0_rt,  4.02_rt,  15.98_rt,
                              16.0_rt, 20.0_rt, 20.02_rt, 32.0_rt};
    const amrex::Real hs[] = {h, h, 0.0_rt, 0.0_rt, h, h, 0.0_rt, 0.0_rt};
    os << "8\n2\n";
    for (const auto x : xs) {
        os << x << "\n";
    }
    os << "0.0\n6.0\n";
    // x outer, y inner
    for (const auto z : hs) {
        os << z << "\n" << z << "\n";
    }
}

/** z0 = 0.5 m for x < 16 and 0 for x > 16: with the wall distance
 *  d = dx / 2 = 1 m, ln(d / z0) = 0.69 is floored at 1 on the west half, and
 *  z0 = 0 is floored at 1e-4 m on the east half.
 */
void write_side_wall_roughness(const std::string& fname)
{
    std::ofstream os(fname);
    os << "4\n2\n0.0\n15.9\n16.1\n32.0\n0.0\n6.0\n";
    for (const amrex::Real z0 : {0.5_rt, 0.5_rt, 0.0_rt, 0.0_rt}) {
        os << z0 << "\n" << z0 << "\n";
    }
}

void set_string(
    const std::string& prefix, const char* key, const std::string& v)
{
    amrex::ParmParse pp(prefix);
    pp.remove(key);
    pp.add(key, v);
}

} // namespace

namespace kynema_sgf_tests {

/** DragTempForcing.side_wall_treatment on a 16 x 4 x 8 periodic mesh with
 *  dx = 2, dy = 1.5 and dz = 1 m and two boxes in x ([0, 7] and [8, 15]), so
 *  that the wall face at x = 16 is also a box boundary and the wall face at
 *  x = 0 is the periodic seam. The blanked cells are at the soil temperature
 *  T_s = 280 K, the fluid cells at 300 K; the velocity is (3, 4, 0.7) m/s.
 */
class TerrainSideWallTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        {
            amrex::ParmParse pp("amr");
            amrex::Vector<int> ncell{{16, 4, 8}};
            pp.addarr("n_cell", ncell);
            pp.add("max_grid_size", 8);
            pp.add("blocking_factor", 2);
        }
        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<amrex::Real> probhi{{32.0_rt, 6.0_rt, 8.0_rt}};
            pp.addarr("prob_hi", probhi);
        }
        {
            amrex::ParmParse pp("incflo");
            pp.add("density", 1.0_rt);
            amrex::Vector<amrex::Real> gvec{0.0, 0.0, -9.81};
            pp.addarr("gravity", gvec);
        }
        {
            amrex::ParmParse pp("transport");
            pp.add("reference_temperature", 300.0_rt);
        }
        {
            amrex::ParmParse pp("Temperature");
            amrex::Vector<std::string> src{"DragTempForcing"};
            pp.addarr("source_terms", src);
        }
        {
            amrex::ParmParse pp("TerrainDrag");
            pp.add("terrain_file", (std::string) "side_wall_terrain.amrwind");
            pp.add(
                "roughness_file", (std::string) "side_wall_terrain.roughness");
        }
        {
            amrex::ParmParse pp("DragTempForcing");
            pp.add("soil_temperature", m_Ts);
        }
    }

    //! Mesh, TerrainDrag fields, temperature equation and initial fields
    void setup(const std::string& treatment)
    {
        write_side_wall_terrain("side_wall_terrain.amrwind", 4.0_rt);
        write_side_wall_roughness("side_wall_terrain.roughness");
        populate_parameters();
        set_string("DragTempForcing", "side_wall_treatment", treatment);
        initialize_mesh();
        auto& pde_mgr = sim().pde_manager();
        pde_mgr.register_icns();
        sim().init_physics();
        sim().create_transport_model();
        m_terrain =
            std::make_unique<kynema_sgf::terraindrag::TerrainDrag>(sim());
        const int nlevels = sim().repo().num_active_levels();
        for (int lev = 0; lev < nlevels; ++lev) {
            m_terrain->initialize_fields(lev, sim().repo().mesh().Geom(lev));
        }
        m_teqn = &pde_mgr.register_transport_pde("Temperature");
        for (const auto fs :
             {kynema_sgf::FieldState::Old, kynema_sgf::FieldState::New,
              kynema_sgf::FieldState::NPH}) {
            sim().repo().get_field("density").state(fs).setVal(1.0_rt);
        }
        m_teqn->fields().mueff.setVal(m_alpha);
        auto& vel = sim().repo().get_field("velocity");
        vel.setVal(m_u, 0, 1, vel.num_grow()[0]);
        vel.setVal(m_v, 1, 1, vel.num_grow()[0]);
        vel.setVal(m_w, 2, 1, vel.num_grow()[0]);
        set_temperature();
        sim().time().delta_t() = m_dt;
        m_teqn->initialize();
    }

    //! T_s in the blanked cells, 300 K in the fluid cells; ghost cells from
    //! the periodic images
    void set_temperature()
    {
        auto& temp = sim().repo().get_field("temperature");
        const auto& blank = sim().repo().get_int_field("terrain_blank");
        const amrex::Real Ts = m_Ts;
        for (int lev = 0; lev < sim().repo().num_active_levels(); ++lev) {
            const auto& t_arrs = temp(lev).arrays();
            const auto& b_arrs = blank(lev).const_arrays();
            amrex::ParallelFor(
                temp(lev),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
                    t_arrs[nbx](i, j, k) =
                        (b_arrs[nbx](i, j, k) == 1) ? Ts : 300.0_rt;
                });
            temp(lev).FillBoundary(sim().repo().mesh().Geom(lev).periodicity());
        }
        amrex::Gpu::streamSynchronize();
    }

    /** Largest difference between the diffusion term of the temperature
     *  equation and the closed form div(alpha grad T): alpha sum_n (T_n - T)
     *  / dx_n^2 over the six faces, or over the two z faces only when the side
     *  faces are closed. With T = T_s exactly in the blanked cells, a closed x
     *  or y face is one whose two temperatures differ and an open one carries
     *  no flux, so the closed form needs no blanking.
     */
    amrex::Real diffusion_error(const bool closed)
    {
        m_teqn->compute_diffusion_term(kynema_sgf::FieldState::New);
        const auto& diff =
            m_teqn->fields().diff_term.state(kynema_sgf::FieldState::New);
        const auto& temp = sim().repo().get_field("temperature");
        const amrex::Real alpha = m_alpha;
        amrex::Real err = 0.0_rt;
        for (int lev = 0; lev < sim().repo().num_active_levels(); ++lev) {
            const auto& dx = sim().repo().mesh().Geom(lev).CellSizeArray();
            const auto& d_arrs = diff(lev).const_arrays();
            const auto& t_arrs = temp(lev).const_arrays();
            err = amrex::max(
                err,
                amrex::ParReduce(
                    amrex::TypeList<amrex::ReduceOpMax>{},
                    amrex::TypeList<amrex::Real>{}, diff(lev),
                    amrex::IntVect(0),
                    [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept
                        -> amrex::GpuTuple<amrex::Real> {
                        const auto& t = t_arrs[nbx];
                        const amrex::Real tc = t(i, j, k);
                        amrex::Real lap =
                            (t(i, j, k + 1) + t(i, j, k - 1) - (2.0_rt * tc)) /
                            (dx[2] * dx[2]);
                        if (!closed) {
                            lap += (t(i + 1, j, k) + t(i - 1, j, k) -
                                    (2.0_rt * tc)) /
                                       (dx[0] * dx[0]) +
                                   (t(i, j + 1, k) + t(i, j - 1, k) -
                                    (2.0_rt * tc)) /
                                       (dx[1] * dx[1]);
                        }
                        return std::abs(d_arrs[nbx](i, j, k) - (alpha * lap));
                    }));
        }
        amrex::ParallelDescriptor::ReduceRealMax(err);
        return err;
    }

    //! DragTempForcing source with the current inputs
    kynema_sgf::Field& drag_temp_source(const std::string& name)
    {
        auto& src = sim().repo().declare_cc_field(name, 1, 0);
        src.setVal(0.0_rt);
        const kynema_sgf::pde::temperature::DragTempForcing forcing(sim());
        for (int lev = 0; lev < sim().repo().num_active_levels(); ++lev) {
            forcing(lev, kynema_sgf::FieldState::New, src(lev));
        }
        return src;
    }

    /** Rate of one x wall, kappa^2 U_p / (ln(d / z0)^2 dx) with
     *  U_p = sqrt(v^2 + w^2), d = dx / 2 = 1 m and ln(d / z0) floored at 1
     *
     *  @param z0 roughness of the cell, before the 1e-4 m floor
     */
    [[nodiscard]] amrex::Real x_wall_rate(const amrex::Real z0) const
    {
        const amrex::Real dx = 2.0_rt;
        const amrex::Real lnr =
            std::max(std::log(0.5_rt * dx / std::max(z0, 1.0e-4_rt)), 1.0_rt);
        const amrex::Real up = std::sqrt((m_v * m_v) + (m_w * m_w));
        return 0.41_rt * 0.41_rt * up / (lnr * lnr * dx);
    }

    std::unique_ptr<kynema_sgf::terraindrag::TerrainDrag> m_terrain;
    kynema_sgf::pde::PDEBase* m_teqn{nullptr};
    const amrex::Real m_Ts{280.0_rt};
    const amrex::Real m_alpha{0.5_rt};
    const amrex::Real m_u{3.0_rt};
    const amrex::Real m_v{4.0_rt};
    const amrex::Real m_w{0.7_rt};
    const amrex::Real m_dt{2.0_rt};
};

TEST_F(TerrainSideWallTest, open_keeps_the_seven_point_laplacian)
{
    setup("open");
    const amrex::Real tol = 1.0e-10_rt;
    EXPECT_LT(diffusion_error(false), tol);
    // Fluid cell next to the wall across the periodic seam
    const auto& diff =
        m_teqn->fields().diff_term.state(kynema_sgf::FieldState::New);
    EXPECT_NEAR(
        utils::field_probe(diff, 0, 15, 1, 2),
        m_alpha * (m_Ts - 300.0_rt) / 4.0_rt, tol);
}

TEST_F(TerrainSideWallTest, adiabatic_closes_the_side_faces_only)
{
    setup("adiabatic");
    const amrex::Real tol = 1.0e-10_rt;
    EXPECT_LT(diffusion_error(true), tol);
    const auto& diff =
        m_teqn->fields().diff_term.state(kynema_sgf::FieldState::New);
    // Periodic seam (i = 15 | 0), box boundary (i = 7 | 8) and in-box wall
    // faces (i = 1 | 2, 9 | 10): no flux
    for (const int i : {15, 0, 7, 8, 2, 9}) {
        EXPECT_NEAR(utils::field_probe(diff, 0, i, 1, 2), 0.0_rt, tol)
            << "i = " << i;
    }
    // The top face of the wall stays open: the fluid cell above the wall
    // receives the flux from it (dz = 1)
    EXPECT_NEAR(
        utils::field_probe(diff, 0, 8, 1, 4), m_alpha * (m_Ts - 300.0_rt), tol);
}

TEST_F(TerrainSideWallTest, log_law_closes_faces_and_adds_the_wall_flux)
{
    setup("log_law");
    const amrex::Real tol = 1.0e-10_rt;
    EXPECT_LT(diffusion_error(true), tol);

    auto& src_log = drag_temp_source("src_log_law");
    set_string("DragTempForcing", "side_wall_treatment", "open");
    auto& src_open = drag_temp_source("src_open");

    // S = (1 - exp(-R dt)) / dt (T_s - theta), one x wall per cell. Cells
    // across the seam (i = 15, x = 31) and in a box (i = 10, x = 21) have
    // z0 = 0 (floored at 1e-4 m); cells at the box boundary (i = 7, x = 15)
    // and in a box (i = 2, x = 5) have z0 = 0.5 m (ln floored at 1). Below the
    // wall top (k = 0 ... 3).
    for (const int i : {15, 10, 7, 2}) {
        const amrex::Real z0 = (i > 7) ? 0.0_rt : 0.5_rt;
        const amrex::Real R = x_wall_rate(z0);
        const amrex::Real S =
            (1.0_rt - std::exp(-R * m_dt)) / m_dt * (m_Ts - 300.0_rt);
        for (int k = 0; k < 4; ++k) {
            EXPECT_NEAR(
                utils::field_probe(src_log, 0, i, 1, k) -
                    utils::field_probe(src_open, 0, i, 1, k),
                S, 1.0e-12_rt)
                << "i = " << i << ", k = " << k;
        }
    }
    // Everywhere else the source is that of open
    const auto& t = sim().repo().get_field("temperature");
    amrex::Real err = 0.0_rt;
    const amrex::Real Ts = m_Ts;
    for (int lev = 0; lev < sim().repo().num_active_levels(); ++lev) {
        const auto& a = src_log(lev).const_arrays();
        const auto& b = src_open(lev).const_arrays();
        const auto& ta = t(lev).const_arrays();
        err = amrex::max(
            err,
            amrex::ParReduce(
                amrex::TypeList<amrex::ReduceOpMax>{},
                amrex::TypeList<amrex::Real>{}, src_log(lev), amrex::IntVect(0),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept
                    -> amrex::GpuTuple<amrex::Real> {
                    const bool fluid = ta[nbx](i, j, k) != Ts;
                    const bool wall = (ta[nbx](i - 1, j, k) == Ts) ||
                                      (ta[nbx](i + 1, j, k) == Ts);
                    if (fluid && wall) {
                        return 0.0_rt;
                    }
                    return std::abs(a[nbx](i, j, k) - b[nbx](i, j, k));
                }));
    }
    amrex::ParallelDescriptor::ReduceRealMax(err);
    EXPECT_EQ(err, 0.0_rt);
}

} // namespace kynema_sgf_tests
