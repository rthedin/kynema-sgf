#include "ks_test_utils/MeshTest.H"
#include "ks_test_utils/test_utils.H"
#include "src/physics/TerrainDrag.H"
#include "src/equation_systems/temperature/source_terms/DragTempForcing.H"
#include "src/equation_systems/icns/source_terms/DragForcing.H"
#include "src/equation_systems/PDEBase.H"
#include "AMReX_ParmParse.H"
#include "AMReX_REAL.H"

#include <cmath>
#include <fstream>
#include <array>
#include <tuple>
#include <utility>

using namespace amrex::literals;

namespace {

/** Two walls of height h on flat ground, periodic along the wall-normal
 *  direction dir (x for dir = 0, y for dir = 1): s in [0, 4] (cells 0, 1) and
 *  s in [16, 20] (cells 8, 9), with a cell size of 2 along s. With dz = 1 and
 *  h = 4 the cells k = 0 ... 3 of these columns are blanked. The wall at s = 0
 *  sits on the periodic seam: its low face is the face between the cells 15
 *  and 0. TerrainDrag computes the ghost cell -1 from the terrain file
 *  (blanked: the file is clamped at s = 0), not from the periodic image 15
 *  (fluid).
 */
void write_side_wall_terrain(
    const std::string& fname, const amrex::Real h, const int dir)
{
    std::ofstream os(fname);
    const amrex::Real ss[] = {0.0_rt,  4.0_rt,  4.02_rt,  15.98_rt,
                              16.0_rt, 20.0_rt, 20.02_rt, 32.0_rt};
    const amrex::Real hs[] = {h, h, 0.0_rt, 0.0_rt, h, h, 0.0_rt, 0.0_rt};
    // x outer, y inner
    if (dir == 0) {
        os << "8\n2\n";
        for (const auto x : ss) {
            os << x << "\n";
        }
        os << "0.0\n6.0\n";
        for (const auto z : hs) {
            os << z << "\n" << z << "\n";
        }
    } else {
        os << "2\n8\n0.0\n6.0\n";
        for (const auto y : ss) {
            os << y << "\n";
        }
        for (int ix = 0; ix < 2; ++ix) {
            for (const auto z : hs) {
                os << z << "\n";
            }
        }
    }
}

/** z0 = 0.5 m for s < 16 and 0 for s > 16: with the wall distance
 *  d = 2 / 2 = 1 m, ln(d / z0) = 0.69 is floored at 1 on the low half, and
 *  z0 = 0 is floored at 1e-4 m on the high half.
 */
void write_side_wall_roughness(const std::string& fname, const int dir)
{
    std::ofstream os(fname);
    const amrex::Real ss[] = {0.0_rt, 15.9_rt, 16.1_rt, 32.0_rt};
    const amrex::Real zs[] = {0.5_rt, 0.5_rt, 0.0_rt, 0.0_rt};
    if (dir == 0) {
        os << "4\n2\n";
        for (const auto x : ss) {
            os << x << "\n";
        }
        os << "0.0\n6.0\n";
        for (const auto z0 : zs) {
            os << z0 << "\n" << z0 << "\n";
        }
    } else {
        os << "2\n4\n0.0\n6.0\n";
        for (const auto y : ss) {
            os << y << "\n";
        }
        for (int ix = 0; ix < 2; ++ix) {
            for (const auto z0 : zs) {
                os << z0 << "\n";
            }
        }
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

/** DragTempForcing and DragForcing.side_wall_treatment on a periodic mesh of
 *  16 cells of 2 m along the wall-normal direction (x or y, the first test
 *  parameter), 4 cells of 1.5 m along the other horizontal direction and 8
 *  cells of 1 m in z, with two boxes along the wall-normal direction
 *  ([0, 7] and [8, 15]), so that the wall face at s = 16 is also a box
 *  boundary and the wall face at s = 0 is the periodic seam. The blanked
 *  cells are at the soil temperature T_s = 280 K, the fluid cells at 300 K;
 *  the velocity is (3, 4, 0.7) m/s. The second test parameter selects the
 *  momentum diffusion operator: tensor (0), scalar (1) or segregated (2).
 */
class TerrainSideWallTest
    : public MeshTest
    , public ::testing::WithParamInterface<std::tuple<int, int>>
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        {
            amrex::ParmParse pp("amr");
            amrex::Vector<int> ncell{{16, 4, 8}};
            std::swap(ncell[0], ncell[wall_dir()]);
            pp.addarr("n_cell", ncell);
            pp.add("max_grid_size", 8);
            pp.add("blocking_factor", 2);
        }
        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<amrex::Real> probhi{{32.0_rt, 6.0_rt, 8.0_rt}};
            std::swap(probhi[0], probhi[wall_dir()]);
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
            amrex::ParmParse pp("ICNS");
            amrex::Vector<std::string> src{"DragForcing"};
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
        {
            amrex::ParmParse pp("velocity_diffusion");
            pp.add("use_tensor_operator", static_cast<int>(op() == 0));
            pp.add("use_segregated_operator", static_cast<int>(op() == 2));
        }
    }

    //! Wall-normal direction of the walls: 0 (x) or 1 (y)
    [[nodiscard]] static int wall_dir() { return std::get<0>(GetParam()); }

    //! Momentum diffusion operator: tensor (0), scalar (1), segregated (2)
    [[nodiscard]] static int op() { return std::get<1>(GetParam()); }

    //! Cell index of the cell s along the wall normal, j = 1 across, height k
    [[nodiscard]] static amrex::IntVect cell(const int s, const int k)
    {
        return (wall_dir() == 0) ? amrex::IntVect(s, 1, k)
                                 : amrex::IntVect(1, s, k);
    }

    //! Probe component n of field at cell(s, k)
    static amrex::Real probe(
        const kynema_sgf::Field& field,
        const int s,
        const int k,
        const int n = 0)
    {
        const auto iv = cell(s, k);
        return utils::field_probe(field, 0, iv[0], iv[1], iv[2], n);
    }

    //! Velocity component parallel to the walls in the horizontal plane
    [[nodiscard]] amrex::Real u_par() const
    {
        return (wall_dir() == 0) ? m_v : m_u;
    }

    //! Mesh, TerrainDrag fields, temperature equation and initial fields
    void setup(
        const std::string& treatment,
        const std::string& momentum_treatment = "open")
    {
        write_side_wall_terrain(
            "side_wall_terrain.amrwind", 4.0_rt, wall_dir());
        write_side_wall_roughness("side_wall_terrain.roughness", wall_dir());
        populate_parameters();
        set_string("DragTempForcing", "side_wall_treatment", treatment);
        set_string("DragForcing", "side_wall_treatment", momentum_treatment);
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
        pde_mgr.icns().fields().mueff.setVal(m_alpha);
        pde_mgr.icns().initialize();
    }

    //! The horizontal component parallel to the walls is u_par() in the fluid
    //! cells and 0 in the blanked cells; the two others are 0
    void set_wall_parallel_velocity()
    {
        auto& vel = sim().repo().get_field("velocity");
        const auto& blank = sim().repo().get_int_field("terrain_blank");
        const amrex::Real v = u_par();
        const int p = 1 - wall_dir();
        for (int lev = 0; lev < sim().repo().num_active_levels(); ++lev) {
            const auto& v_arrs = vel(lev).arrays();
            const auto& b_arrs = blank(lev).const_arrays();
            amrex::ParallelFor(
                vel(lev),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
                    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                        v_arrs[nbx](i, j, k, n) = 0.0_rt;
                    }
                    v_arrs[nbx](i, j, k, p) =
                        (b_arrs[nbx](i, j, k) == 1) ? 0.0_rt : v;
                });
            vel(lev).FillBoundary(sim().repo().mesh().Geom(lev).periodicity());
        }
        amrex::Gpu::streamSynchronize();
    }

    /** Largest difference between the momentum diffusion term and its closed
     *  form for the velocity of set_wall_parallel_velocity(): the parallel
     *  component p varies along the wall normal d and in z only, so all the
     *  terms of div(mu (grad u + grad u^T)) (tensor operator) or mu lap(u)
     *  (scalar and segregated operators) other than mu (d2u_p/dd2 +
     *  d2u_p/dz2) vanish, and only the z part remains when the side faces are
     *  closed.
     */
    amrex::Real momentum_diffusion_error(const bool closed)
    {
        auto& icns = sim().pde_manager().icns();
        icns.compute_diffusion_term(kynema_sgf::FieldState::New);
        const auto& diff =
            icns.fields().diff_term.state(kynema_sgf::FieldState::New);
        const auto& vel = sim().repo().get_field("velocity");
        const amrex::Real mu = m_alpha;
        const int d = wall_dir();
        const int p = 1 - d;
        amrex::Real err = 0.0_rt;
        for (int lev = 0; lev < sim().repo().num_active_levels(); ++lev) {
            const auto& dx = sim().repo().mesh().Geom(lev).CellSizeArray();
            const auto& d_arrs = diff(lev).const_arrays();
            const auto& v_arrs = vel(lev).const_arrays();
            err = amrex::max(
                err,
                amrex::ParReduce(
                    amrex::TypeList<amrex::ReduceOpMax>{},
                    amrex::TypeList<amrex::Real>{}, diff(lev),
                    amrex::IntVect(0),
                    [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept
                        -> amrex::GpuTuple<amrex::Real> {
                        const auto& v = v_arrs[nbx];
                        const amrex::IntVect iv(i, j, k);
                        const amrex::IntVect ed =
                            amrex::IntVect::TheDimensionVector(d);
                        const amrex::IntVect ez =
                            amrex::IntVect::TheDimensionVector(2);
                        const amrex::Real vc = v(iv, p);
                        amrex::Real lap =
                            (v(iv + ez, p) + v(iv - ez, p) - (2.0_rt * vc)) /
                            (dx[2] * dx[2]);
                        if (!closed) {
                            lap += (v(iv + ed, p) + v(iv - ed, p) -
                                    (2.0_rt * vc)) /
                                   (dx[d] * dx[d]);
                        }
                        const auto& df = d_arrs[nbx];
                        return amrex::max(
                            std::abs(df(iv, p) - (mu * lap)),
                            amrex::max(
                                std::abs(df(iv, d)), std::abs(df(iv, 2))));
                    }));
        }
        amrex::ParallelDescriptor::ReduceRealMax(err);
        return err;
    }

    //! DragForcing source with the current inputs
    kynema_sgf::Field& drag_source(const std::string& name)
    {
        auto& src = sim().repo().declare_cc_field(name, AMREX_SPACEDIM, 0);
        src.setVal(0.0_rt);
        const kynema_sgf::pde::icns::DragForcing forcing(sim());
        for (int lev = 0; lev < sim().repo().num_active_levels(); ++lev) {
            forcing(lev, kynema_sgf::FieldState::New, src(lev));
        }
        return src;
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

    /** Rate of one wall, kappa^2 U_p / (ln(d / z0)^2 dn) with dn = 2 m,
     *  U_p = sqrt(u_par^2 + w^2), d = dn / 2 = 1 m and ln(d / z0) floored at 1
     *
     *  @param z0 roughness of the cell, before the 1e-4 m floor
     */
    [[nodiscard]] amrex::Real wall_rate(const amrex::Real z0) const
    {
        const amrex::Real dn = 2.0_rt;
        const amrex::Real lnr =
            std::max(std::log(0.5_rt * dn / std::max(z0, 1.0e-4_rt)), 1.0_rt);
        const amrex::Real up = std::sqrt((u_par() * u_par()) + (m_w * m_w));
        return 0.41_rt * 0.41_rt * up / (lnr * lnr * dn);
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

//! Largest |a - b| over the cells that are not fluid cells next to a wall
//! (the cells s = 15, 10, 7, 2 below the wall top k < 4)
amrex::Real
diff_away_from_walls(kynema_sgf::Field& a, kynema_sgf::Field& b, const int dir)
{
    const int ncomp = a.num_comp();
    amrex::Real err = 0.0_rt;
    for (int lev = 0; lev < a.repo().num_active_levels(); ++lev) {
        const auto& aa = a(lev).const_arrays();
        const auto& bb = b(lev).const_arrays();
        err = amrex::max(
            err,
            amrex::ParReduce(
                amrex::TypeList<amrex::ReduceOpMax>{},
                amrex::TypeList<amrex::Real>{}, a(lev), amrex::IntVect(0),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept
                    -> amrex::GpuTuple<amrex::Real> {
                    const int s = (dir == 0) ? i : j;
                    if ((k < 4) &&
                        ((s == 15) || (s == 10) || (s == 7) || (s == 2))) {
                        return 0.0_rt;
                    }
                    amrex::Real d = 0.0_rt;
                    for (int n = 0; n < ncomp; ++n) {
                        d = amrex::max(
                            d, std::abs(
                                   aa[nbx](i, j, k, n) - bb[nbx](i, j, k, n)));
                    }
                    return d;
                }));
    }
    amrex::ParallelDescriptor::ReduceRealMax(err);
    return err;
}

TEST_P(TerrainSideWallTest, open_keeps_the_seven_point_laplacian)
{
    setup("open");
    const amrex::Real tol = 1.0e-10_rt;
    EXPECT_LT(diffusion_error(false), tol);
    // Fluid cell next to the wall across the periodic seam
    const auto& diff =
        m_teqn->fields().diff_term.state(kynema_sgf::FieldState::New);
    EXPECT_NEAR(probe(diff, 15, 2), m_alpha * (m_Ts - 300.0_rt) / 4.0_rt, tol);
}

TEST_P(TerrainSideWallTest, adiabatic_closes_the_side_faces_only)
{
    setup("adiabatic");
    const amrex::Real tol = 1.0e-10_rt;
    EXPECT_LT(diffusion_error(true), tol);
    const auto& diff =
        m_teqn->fields().diff_term.state(kynema_sgf::FieldState::New);
    // Periodic seam (15 | 0), box boundary (7 | 8) and in-box wall faces
    // (1 | 2, 9 | 10): no flux
    for (const int i : {15, 0, 7, 8, 2, 9}) {
        EXPECT_NEAR(probe(diff, i, 2), 0.0_rt, tol) << "s = " << i;
    }
    // The top face of the wall stays open: the fluid cell above the wall
    // receives the flux from it (dz = 1)
    EXPECT_NEAR(probe(diff, 8, 4), m_alpha * (m_Ts - 300.0_rt), tol);
}

TEST_P(TerrainSideWallTest, log_law_closes_faces_and_adds_the_wall_flux)
{
    setup("log_law");
    const amrex::Real tol = 1.0e-10_rt;
    EXPECT_LT(diffusion_error(true), tol);

    auto& src_log = drag_temp_source("src_log_law");
    set_string("DragTempForcing", "side_wall_treatment", "open");
    auto& src_open = drag_temp_source("src_open");

    // S = (1 - exp(-R dt)) / dt (T_s - theta), one wall per cell. Cells
    // across the seam (15) and in a box (10) have z0 = 0 (floored at 1e-4 m);
    // cells at the box boundary (7) and in a box (2) have z0 = 0.5 m (ln
    // floored at 1). Below the wall top (k = 0 ... 3).
    for (const int i : {15, 10, 7, 2}) {
        const amrex::Real z0 = (i > 7) ? 0.0_rt : 0.5_rt;
        const amrex::Real R = wall_rate(z0);
        const amrex::Real S =
            (1.0_rt - std::exp(-R * m_dt)) / m_dt * (m_Ts - 300.0_rt);
        for (int k = 0; k < 4; ++k) {
            EXPECT_NEAR(
                probe(src_log, i, k) - probe(src_open, i, k), S, 1.0e-12_rt)
                << "s = " << i << ", k = " << k;
        }
    }
    // Everywhere else the source is that of open
    EXPECT_EQ(diff_away_from_walls(src_log, src_open, wall_dir()), 0.0_rt);
}

TEST_P(TerrainSideWallTest, momentum_open_keeps_the_laplacian)
{
    setup("open");
    set_wall_parallel_velocity();
    const amrex::Real tol = 1.0e-10_rt;
    EXPECT_LT(momentum_diffusion_error(false), tol);
    // Fluid cell next to the wall across the periodic seam: mu (0 - u) / dn^2
    const auto& diff = sim().pde_manager().icns().fields().diff_term.state(
        kynema_sgf::FieldState::New);
    EXPECT_NEAR(
        probe(diff, 15, 2, 1 - wall_dir()), -m_alpha * u_par() / 4.0_rt, tol);
}

TEST_P(TerrainSideWallTest, momentum_log_law_closes_the_side_faces_only)
{
    setup("open", "log_law");
    set_wall_parallel_velocity();
    const amrex::Real tol = 1.0e-10_rt;
    EXPECT_LT(momentum_diffusion_error(true), tol);
    const auto& diff = sim().pde_manager().icns().fields().diff_term.state(
        kynema_sgf::FieldState::New);
    const int p = 1 - wall_dir();
    // Periodic seam, box boundary and in-box wall faces: no stress
    for (const int i : {15, 0, 7, 8, 2, 9}) {
        EXPECT_NEAR(probe(diff, i, 2, p), 0.0_rt, tol) << "s = " << i;
    }
    // The top face of the wall stays open (dz = 1)
    EXPECT_NEAR(probe(diff, 8, 4, p), -m_alpha * u_par(), tol);
    // The temperature faces are not closed by the momentum input
    EXPECT_LT(diffusion_error(false), tol);
}

TEST_P(TerrainSideWallTest, momentum_log_law_adds_the_wall_stress)
{
    setup("open", "log_law");
    auto& src_log = drag_source("src_log_law");
    set_string("DragForcing", "side_wall_treatment", "open");
    auto& src_open = drag_source("src_open");

    // S_c = -(1 - exp(-R dt)) / dt u_c for the components parallel to the
    // wall, with R from U_p = sqrt(u_par^2 + w^2); none for the normal one
    const amrex::Real vel[] = {m_u, m_v, m_w};
    for (const int i : {15, 10, 7, 2}) {
        const amrex::Real z0 = (i > 7) ? 0.0_rt : 0.5_rt;
        const amrex::Real g = (1.0_rt - std::exp(-wall_rate(z0) * m_dt)) / m_dt;
        for (int k = 0; k < 4; ++k) {
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                const amrex::Real expected =
                    (n == wall_dir()) ? 0.0_rt : -g * vel[n];
                EXPECT_NEAR(
                    probe(src_log, i, k, n) - probe(src_open, i, k, n),
                    expected, 1.0e-12_rt)
                    << "s = " << i << ", k = " << k << ", n = " << n;
            }
        }
    }
    // Everywhere else the source is that of open
    EXPECT_EQ(diff_away_from_walls(src_log, src_open, wall_dir()), 0.0_rt);
}

std::string
side_wall_case_name(const ::testing::TestParamInfo<std::tuple<int, int>>& info)
{
    const std::array<std::string, 3> ops{"tensor", "scalar", "segregated"};
    return std::string(std::get<0>(info.param) == 0 ? "x" : "y") + "_walls_" +
           ops[std::get<1>(info.param)];
}

INSTANTIATE_TEST_SUITE_P(
    WallsAndOperators,
    TerrainSideWallTest,
    ::testing::Combine(::testing::Values(0, 1), ::testing::Values(0, 1, 2)),
    side_wall_case_name);

} // namespace kynema_sgf_tests
