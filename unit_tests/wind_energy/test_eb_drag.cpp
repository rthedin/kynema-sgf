// Tests of EBDrag, EBDragForcing and EBDragTempForcing (KYNEMA_SGF_ENABLE_EB)
#include "ks_test_utils/MeshTest.H"
#include "ks_test_utils/test_utils.H"
#include "src/physics/EBDrag.H"
#include "src/equation_systems/icns/source_terms/EBDragForcing.H"
#include "src/equation_systems/temperature/source_terms/EBDragTempForcing.H"
#include "AMReX_EB2.H"
#include "AMReX_ParReduce.H"
#include "AMReX_REAL.H"
#include <cmath>
#include <limits>
#include <numbers>

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

//! Round-off tolerance for values of order one, in double or single precision
constexpr amrex::Real tol =
    1000.0_rt * std::numeric_limits<amrex::Real>::epsilon();

// The device lambdas sit in free functions: nvcc does not accept them in the
// private TestBody of a TEST_F

//! Largest |a(i,j,k,n) - c_n b| over valid cells, b the solid fraction
amrex::Real max_error_scaled(
    const amrex::MultiFab& a,
    const amrex::MultiFab& blank,
    const int ncomp,
    const amrex::GpuArray<amrex::Real, 3> c)
{
    const auto& a_arrs = a.const_arrays();
    const auto& b_arrs = blank.const_arrays();
    amrex::Real err = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpMax>{}, amrex::TypeList<amrex::Real>{},
        a, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(
            int nbx, int i, int j, int k) -> amrex::GpuTuple<amrex::Real> {
            amrex::Real e = 0.0_rt;
            for (int n = 0; n < ncomp; ++n) {
                e = amrex::max(
                    e, std::abs(
                           a_arrs[nbx](i, j, k, n) -
                           (c[n] * b_arrs[nbx](i, j, k))));
            }
            return {e};
        });
    amrex::ParallelDescriptor::ReduceRealMax(err);
    return err;
}

//! Largest |b - b_exact| over valid and ghost cells, where b_exact is 1 in
//! the cells lo <= (i, j, k) <= hi and 0 elsewhere. i and j are taken
//! modulo n (periodic x and y); k is not (walls in z).
amrex::Real max_error_cell_box(
    const amrex::MultiFab& blank,
    const amrex::IntVect& ngrow,
    const amrex::IntVect lo,
    const amrex::IntVect hi,
    const int n)
{
    const auto& b_arrs = blank.const_arrays();
    amrex::Real err = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpMax>{}, amrex::TypeList<amrex::Real>{},
        blank, ngrow,
        [=] AMREX_GPU_DEVICE(
            int nbx, int i, int j, int k) -> amrex::GpuTuple<amrex::Real> {
            const int ip = ((i % n) + n) % n;
            const int jp = ((j % n) + n) % n;
            const bool inside = (ip >= lo[0]) && (ip <= hi[0]) &&
                                (jp >= lo[1]) && (jp <= hi[1]) &&
                                (k >= lo[2]) && (k <= hi[2]);
            return {
                std::abs(b_arrs[nbx](i, j, k) - (inside ? 1.0_rt : 0.0_rt))};
        });
    amrex::ParallelDescriptor::ReduceRealMax(err);
    return err;
}

//! Smallest solid fraction of the ghost cells k = -1 below the domain
amrex::Real min_ghost_below(const amrex::MultiFab& blank)
{
    const auto& b_arrs = blank.const_arrays();
    amrex::Real bmin = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpMin>{}, amrex::TypeList<amrex::Real>{},
        blank, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(
            int nbx, int i, int j, int k) -> amrex::GpuTuple<amrex::Real> {
            return {(k == 0) ? b_arrs[nbx](i, j, -1) : 1.0_rt};
        });
    amrex::ParallelDescriptor::ReduceRealMin(bmin);
    return bmin;
}

} // namespace

class EBDragTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        {
            amrex::ParmParse pp("amr");
            amrex::Vector<int> ncell{{m_n, m_n, m_n}};
            pp.addarr("n_cell", ncell);
            // Several boxes, so that the blanking crosses box boundaries
            pp.add("max_grid_size", m_n / 2);
            pp.add("blocking_factor", 2);
        }
        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<amrex::Real> problo{{0.0_rt, 0.0_rt, 0.0_rt}};
            amrex::Vector<amrex::Real> probhi{{m_len, m_len, m_len}};
            amrex::Vector<int> periodic{{1, 1, 0}};
            pp.addarr("prob_lo", problo);
            pp.addarr("prob_hi", probhi);
            pp.addarr("is_periodic", periodic);
        }
        for (const std::string face : {"zlo", "zhi"}) {
            amrex::ParmParse pp(face);
            pp.add("type", std::string("slip_wall"));
        }
        {
            amrex::ParmParse pp("incflo");
            amrex::Vector<std::string> physics{"EBDrag"};
            pp.addarr("physics", physics);
        }
    }

    //! A box body; its faces cut cells at quarter and half widths
    static void set_box()
    {
        amrex::ParmParse pp("eb2");
        pp.add("geom_type", std::string("box"));
        pp.addarr(
            "box_lo", amrex::Vector<amrex::Real>{2.25_rt, 2.5_rt, 1.75_rt});
        pp.addarr(
            "box_hi", amrex::Vector<amrex::Real>{5.5_rt, 6.25_rt, 4.5_rt});
        pp.add("box_has_fluid_inside", 0);
    }

    //! A box body with its faces on cell faces: cells 0-2 in x, 3-5 in y
    //! and up to 3 in z. It extends through the x periodic seam's low side
    //! and below the domain, so that ghost cells on both are solid.
    static void set_aligned_box()
    {
        amrex::ParmParse pp("eb2");
        pp.add("geom_type", std::string("box"));
        pp.addarr(
            "box_lo", amrex::Vector<amrex::Real>{0.0_rt, 3.0_rt, -2.0_rt});
        pp.addarr("box_hi", amrex::Vector<amrex::Real>{3.0_rt, 6.0_rt, 4.0_rt});
        pp.add("box_has_fluid_inside", 0);
    }

    //! Mesh, EBDrag and its blanking; returns eb_blank
    kynema_sgf::Field& setup()
    {
        populate_parameters();
        initialize_mesh();
        sim().pde_manager().register_icns();
        sim().init_physics();
        const int nlevels = sim().repo().num_active_levels();
        for (auto& pp : sim().physics()) {
            for (int lev = 0; lev < nlevels; ++lev) {
                pp->initialize_fields(lev, sim().mesh().Geom(lev));
            }
        }
        return sim().repo().get_field("eb_blank");
    }

    [[nodiscard]] amrex::Real cell_volume() const
    {
        const amrex::Real d = m_len / m_n;
        return d * d * d;
    }

    int m_n{8};
    amrex::Real m_len{8.0_rt};
};

//! Solid fraction of a box: 1 inside, 0 outside, exact in cells cut by one
//! face, and the box volume in total
TEST_F(EBDragTest, solid_fraction_box)
{
    set_box();
    const auto& blank = setup();
    // Inside and outside
    EXPECT_EQ(utils::field_probe(blank, 0, 4, 4, 3), 1.0_rt);
    EXPECT_EQ(utils::field_probe(blank, 0, 0, 0, 0), 0.0_rt);
    EXPECT_EQ(utils::field_probe(blank, 0, 7, 7, 7), 0.0_rt);
    // Cut by one face: x = 2.25 leaves 0.75 of cell 2; x = 5.5 leaves 0.5 of
    // cell 5; y = 6.25 leaves 0.25 of cell 6; z = 1.75 leaves 0.25 of cell 1
    EXPECT_NEAR(utils::field_probe(blank, 0, 2, 4, 3), 0.75_rt, tol);
    EXPECT_NEAR(utils::field_probe(blank, 0, 5, 4, 3), 0.5_rt, tol);
    EXPECT_NEAR(utils::field_probe(blank, 0, 4, 6, 3), 0.25_rt, tol);
    EXPECT_NEAR(utils::field_probe(blank, 0, 4, 4, 1), 0.25_rt, tol);
    // Total solid volume vs the box volume 3.25 x 3.75 x 2.75. EB2 keeps one
    // cut plane per cell, so cells along an edge of the box lose part of
    // their solid volume: the total is 10.4 % low with 3 to 4 cells across
    // the box, and 4.19 % on a mesh twice as fine (next test)
    const amrex::Real exact = 3.25_rt * 3.75_rt * 2.75_rt;
    const amrex::Real vol = blank(0).sum(0) * cell_volume();
    EXPECT_LT(vol, exact);
    EXPECT_NEAR(vol, exact, 0.11_rt * exact);
    EXPECT_GE(utils::field_min(blank), 0.0_rt);
    EXPECT_LE(utils::field_max(blank), 1.0_rt);
}

//! The box volume on a mesh twice as fine. The faces x = 2.25, y = 6.25 and
//! z = 1.75 still cut cells, and the solid volume is 4.19 % low against
//! 10.4 % on the 1 m mesh. The loss is larger than half of each edge cell
//! alone would give (0.9 %), and falls at about first order here.
TEST_F(EBDragTest, solid_fraction_box_refined)
{
    m_n = 16;
    set_box();
    const auto& blank = setup();
    const amrex::Real exact = 3.25_rt * 3.75_rt * 2.75_rt;
    const amrex::Real vol = blank(0).sum(0) * cell_volume();
    // Measured: 32.11197917
    EXPECT_NEAR(vol, 32.11197917_rt, 1.0e-6_rt * exact);
    EXPECT_NEAR(vol / exact, 1.0_rt - 0.0419_rt, 0.0005_rt);
    // Cut by one face: x = 2.25 leaves 0.5 of cell 4 on the 0.5 m mesh
    EXPECT_NEAR(utils::field_probe(blank, 0, 4, 8, 6), 0.5_rt, tol);
}

//! A box with its faces on cell faces is blanked exactly, in valid cells
//! and in ghost cells: periodic in x and y, below the domain in z
TEST_F(EBDragTest, solid_fraction_box_aligned)
{
    set_aligned_box();
    const auto& blank = setup();
    EXPECT_EQ(
        max_error_cell_box(
            blank(0), blank.num_grow(), {0, 3, -1}, {2, 5, 3}, m_n),
        0.0_rt);
    EXPECT_EQ(blank(0).sum(0) * cell_volume(), 36.0_rt);
    // The index space is popped once eb_blank is built: FillPatch keeps its
    // paths without EB
    EXPECT_EQ(amrex::EB2::TopIndexSpaceIfPresent(), nullptr);
}

//! eb_blank is rebuilt after a regrid
TEST_F(EBDragTest, solid_fraction_rebuilt_on_regrid)
{
    set_aligned_box();
    auto& blank = setup();
    blank.setVal(-1.0_rt);
    for (auto& pp : sim().physics()) {
        pp->post_regrid_actions();
    }
    EXPECT_EQ(
        max_error_cell_box(
            blank(0), blank.num_grow(), {0, 3, -1}, {2, 5, 3}, m_n),
        0.0_rt);
}

//! Total solid volume of a sphere on a finer mesh
TEST_F(EBDragTest, solid_fraction_sphere_volume)
{
    m_n = 32;
    {
        amrex::ParmParse pp("eb2");
        pp.add("geom_type", std::string("sphere"));
        pp.addarr(
            "sphere_center",
            amrex::Vector<amrex::Real>{4.0_rt, 4.0_rt, 4.0_rt});
        pp.add("sphere_radius", 2.5_rt);
        pp.add("sphere_has_fluid_inside", 0);
    }
    const auto& blank = setup();
    const amrex::Real vol = blank(0).sum(0) * cell_volume();
    const amrex::Real exact = 4.0_rt / 3.0_rt *
                              std::numbers::pi_v<amrex::Real> * 2.5_rt *
                              2.5_rt * 2.5_rt;
    // 0.50 % low with 10 cells per radius
    EXPECT_NEAR(vol, exact, 0.01_rt * exact);
    EXPECT_EQ(utils::field_probe(blank, 0, 16, 16, 16), 1.0_rt);
    EXPECT_EQ(utils::field_probe(blank, 0, 0, 0, 0), 0.0_rt);
}

//! S_n = -min(Cd / (dz |u|), 1000 / dz) |u| u_n b, applied once per component
TEST_F(EBDragTest, momentum_source)
{
    set_box();
    {
        amrex::ParmParse pp("EBDragForcing");
        pp.add("drag_coefficient", 10.0_rt);
    }
    const auto& blank = setup();
    auto& vel = sim().repo().get_field("velocity");
    const amrex::Real u[3] = {3.0_rt, -4.0_rt, 12.0_rt}; // |u| = 13
    for (int n = 0; n < 3; ++n) {
        vel.setVal(u[n], n, 1, vel.num_grow()[0]);
    }
    auto& src = sim().repo().declare_field("ebdrag_src", 3, 0);
    src.setVal(0.0_rt);
    const kynema_sgf::pde::icns::EBDragForcing forcing(sim());
    forcing(0, kynema_sgf::FieldState::New, src(0));
    // |u| = 13 > Cd / cd_max: S_n = -(Cd / dz) u_n b, dz = 1
    const amrex::Real err = max_error_scaled(
        src(0), blank(0), 3,
        {-10.0_rt * u[0], -10.0_rt * u[1], -10.0_rt * u[2]});
    EXPECT_LT(err, 100.0_rt * tol);
    EXPECT_NEAR(
        utils::field_probe(src, 0, 4, 4, 3, 0), -30.0_rt, 100.0_rt * tol);
    EXPECT_NEAR(
        utils::field_probe(src, 0, 2, 4, 3, 2), -90.0_rt, 100.0_rt * tol);
    EXPECT_EQ(utils::field_probe(src, 0, 0, 0, 0, 1), 0.0_rt);

    // Near rest the rate is capped at 1000 / dz: S_n = -1000 |u| u_n b
    vel.setVal(0.0_rt);
    vel.setVal(1.0e-4_rt, 0, 1, vel.num_grow()[0]);
    src.setVal(0.0_rt);
    forcing(0, kynema_sgf::FieldState::New, src(0));
    EXPECT_NEAR(
        utils::field_probe(src, 0, 4, 4, 3, 0), -1000.0_rt * 1.0e-8_rt,
        1.0e-5_rt * tol);
}

//! Velocity u everywhere and the momentum source of EBDragForcing in src
void eval_momentum_source(
    kynema_sgf::CFDSim& sim,
    kynema_sgf::Field& src,
    const amrex::GpuArray<amrex::Real, 3> u)
{
    auto& vel = sim.repo().get_field("velocity");
    for (int n = 0; n < 3; ++n) {
        vel.setVal(u[n], n, 1, vel.num_grow()[0]);
    }
    src.setVal(0.0_rt);
    const kynema_sgf::pde::icns::EBDragForcing forcing(sim);
    forcing(0, kynema_sgf::FieldState::New, src(0));
}

//! Log-law rate coefficient (kappa / ln(h / z0))^2 / delta, kappa = 0.41
amrex::Real log_law_coefficient(
    const amrex::Real h, const amrex::Real z0, const amrex::Real delta)
{
    const amrex::Real r = 0.41_rt / std::log(h / z0);
    return r * r / delta;
}

//! The default (no wall_model) and wall_model = none give the same source,
//! bit for bit: the drag alone
TEST_F(EBDragTest, wall_model_default_off)
{
    set_box();
    {
        amrex::ParmParse pp("EBDragForcing");
        pp.add("drag_coefficient", 10.0_rt);
    }
    const auto& blank = setup();
    auto& src_default = sim().repo().declare_field("ebdrag_src_default", 3, 0);
    auto& src_none = sim().repo().declare_field("ebdrag_src_none", 3, 0);
    const amrex::GpuArray<amrex::Real, 3> u{3.0_rt, -4.0_rt, 12.0_rt};
    eval_momentum_source(sim(), src_default, u);
    {
        amrex::ParmParse pp("EBDragForcing");
        pp.add("wall_model", std::string("none"));
    }
    eval_momentum_source(sim(), src_none, u);
    amrex::MultiFab::Subtract(src_none(0), src_default(0), 0, 0, 3, 0);
    EXPECT_EQ(src_none(0).norminf(0, 3, amrex::IntVect(0)), 0.0_rt);
    // The drag alone, also in the cells next to the body faces
    const amrex::Real err = max_error_scaled(
        src_default(0), blank(0), 3,
        {-10.0_rt * u[0], -10.0_rt * u[1], -10.0_rt * u[2]});
    EXPECT_LT(err, 100.0_rt * tol);
}

//! Log-law surface stress in cut cells and in a cell next to a cut cell,
//! against u*^2 / delta with u* = kappa |u_t| / ln(h / z0) and h the distance
//! from the face to the fluid centroid, taken from the geometry. With the wall
//! model the mostly-fluid cells (b <= 1/2) have no drag; the others keep it.
TEST_F(EBDragTest, wall_model_log_law_cut_cells)
{
    set_box();
    const amrex::Real z0 = 0.01_rt;
    {
        amrex::ParmParse pp("EBDragForcing");
        pp.add("drag_coefficient", 10.0_rt);
        pp.add("wall_model", std::string("log_law"));
        pp.add("wall_roughness_length", z0);
    }
    setup();
    auto& src = sim().repo().declare_field("ebdrag_src", 3, 0);
    const amrex::GpuArray<amrex::Real, 3> u{3.0_rt, -4.0_rt, 12.0_rt};
    eval_momentum_source(sim(), src, u);
    const amrex::Real t = 1000.0_rt * tol;

    // Cell (4, 6, 3), b = 0.25: the face y = 6.25 has the solid at y < 6.25.
    // The fluid fills 6.25 < y < 7, centroid 6.625: h = 0.375. The stress acts
    // on u and w, with |u_t| = sqrt(3^2 + 12^2); v has no source.
    {
        const amrex::Real c = log_law_coefficient(0.375_rt, z0, 1.0_rt);
        const amrex::Real ut = std::sqrt(153.0_rt);
        for (int n = 0; n < 3; ++n) {
            const amrex::Real wall = (n == 1) ? 0.0_rt : -c * ut * u[n];
            EXPECT_NEAR(utils::field_probe(src, 0, 4, 6, 3, n), wall, t)
                << "n = " << n;
        }
        // The wall stress of u is 0.319926 m/s^2 at |u_t| = 5 (audit script)
        EXPECT_NEAR(c * 5.0_rt * 5.0_rt, 0.3199260722594678_rt, tol);
    }
    // Cell (5, 4, 3), b = 0.5: the face x = 5.5, solid at x < 5.5. Fluid
    // centroid 5.75: h = 0.25. The stress acts on v and w.
    {
        const amrex::Real c = log_law_coefficient(0.25_rt, z0, 1.0_rt);
        const amrex::Real ut = std::sqrt(160.0_rt);
        for (int n = 0; n < 3; ++n) {
            const amrex::Real wall = (n == 0) ? 0.0_rt : -c * ut * u[n];
            EXPECT_NEAR(utils::field_probe(src, 0, 5, 4, 3, n), wall, t)
                << "n = " << n;
        }
    }
    // Cell (1, 4, 3), b = 0: the face x = 2.25 cuts cell 2 (b = 0.75 > 1/2),
    // so the wall cell is cell 1. Its centroid 1.5: h = 0.75.
    {
        const amrex::Real c = log_law_coefficient(0.75_rt, z0, 1.0_rt);
        const amrex::Real ut = std::sqrt(160.0_rt);
        for (int n = 0; n < 3; ++n) {
            const amrex::Real wall = (n == 0) ? 0.0_rt : -c * ut * u[n];
            EXPECT_NEAR(utils::field_probe(src, 0, 1, 4, 3, n), wall, t)
                << "n = " << n;
        }
        // Cell 2 itself is mostly solid: the drag alone, as without the model
        EXPECT_NEAR(
            utils::field_probe(src, 0, 2, 4, 3, 1), -10.0_rt * 0.75_rt * u[1],
            t);
    }
    // Cell (4, 4, 1), b = 0.25: the face z = 1.75 with the solid above. Fluid
    // 1 < z < 1.75, centroid 1.375: h = 0.375. The stress acts on u and v.
    {
        const amrex::Real c = log_law_coefficient(0.375_rt, z0, 1.0_rt);
        const amrex::Real ut = 5.0_rt;
        for (int n = 0; n < 3; ++n) {
            const amrex::Real wall = (n == 2) ? 0.0_rt : -c * ut * u[n];
            EXPECT_NEAR(utils::field_probe(src, 0, 4, 4, 1, n), wall, t)
                << "n = " << n;
        }
    }
    // Away from the body: nothing
    for (int n = 0; n < 3; ++n) {
        EXPECT_EQ(utils::field_probe(src, 0, 0, 0, 6, n), 0.0_rt);
    }
}

//! A face on a cell face gives h = delta / 2, also across the periodic seam;
//! a body below a non-periodic domain face gets no stress there (the boundary
//! condition of that face applies)
TEST_F(EBDragTest, wall_model_log_law_aligned)
{
    set_aligned_box();
    const amrex::Real z0 = 0.05_rt;
    {
        amrex::ParmParse pp("EBDragForcing");
        pp.add("drag_coefficient", 0.0_rt);
        pp.add("wall_model", std::string("log_law"));
        pp.add("wall_roughness_length", z0);
    }
    setup();
    auto& src = sim().repo().declare_field("ebdrag_src", 3, 0);
    const amrex::GpuArray<amrex::Real, 3> u{2.0_rt, 1.0_rt, -2.0_rt};
    eval_momentum_source(sim(), src, u);
    const amrex::Real c = log_law_coefficient(0.5_rt, z0, 1.0_rt);
    const amrex::Real t = 1000.0_rt * tol;
    // Cell (3, 4, 2) east of x = 3 and cell (7, 4, 2) west of the seam x = 8
    // (= 0): stress on v and w
    for (const int i : {3, 7}) {
        EXPECT_EQ(utils::field_probe(src, 0, i, 4, 2, 0), 0.0_rt);
        for (const int n : {1, 2}) {
            EXPECT_NEAR(
                utils::field_probe(src, 0, i, 4, 2, n),
                -c * std::sqrt(5.0_rt) * u[n], t)
                << "i = " << i << " n = " << n;
        }
    }
    // Cell (1, 4, 4) above z = 4: stress on u and v
    for (const int n : {0, 1}) {
        EXPECT_NEAR(
            utils::field_probe(src, 0, 1, 4, 4, n),
            -c * std::sqrt(5.0_rt) * u[n], t);
    }
    EXPECT_EQ(utils::field_probe(src, 0, 1, 4, 4, 2), 0.0_rt);
    // Cell (1, 2, 0), next to the box face y = 3 in the bottom row: the
    // stress of that face on u and w
    for (const int n : {0, 2}) {
        EXPECT_NEAR(
            utils::field_probe(src, 0, 1, 2, 0, n),
            -c * std::sqrt(8.0_rt) * u[n], t);
    }
}

//! A solid layer for z < 0.25: the cells of the bottom row are mostly fluid
//! (b = 0.25) and their neighbours below are solid ghost cells, but z is not
//! periodic, so the zlo boundary condition and not the wall model applies there
TEST_F(EBDragTest, wall_model_skips_domain_faces)
{
    {
        amrex::ParmParse pp("eb2");
        pp.add("geom_type", std::string("box"));
        pp.addarr(
            "box_lo", amrex::Vector<amrex::Real>{-4.0_rt, -4.0_rt, -3.0_rt});
        pp.addarr(
            "box_hi", amrex::Vector<amrex::Real>{12.0_rt, 12.0_rt, 0.25_rt});
        pp.add("box_has_fluid_inside", 0);
    }
    {
        amrex::ParmParse pp("EBDragForcing");
        pp.add("drag_coefficient", 0.0_rt);
        pp.add("wall_model", std::string("log_law"));
        pp.add("wall_roughness_length", 0.01_rt);
    }
    const auto& blank = setup();
    // The bottom row is cut and the ghost cells below it are solid
    EXPECT_NEAR(utils::field_probe(blank, 0, 3, 3, 0), 0.25_rt, tol);
    EXPECT_EQ(utils::field_max(blank), 0.25_rt);
    EXPECT_EQ(min_ghost_below(blank(0)), 1.0_rt);
    auto& src = sim().repo().declare_field("ebdrag_src", 3, 0);
    eval_momentum_source(sim(), src, {5.0_rt, 0.0_rt, 0.0_rt});
    EXPECT_EQ(src(0).norminf(0, 3, amrex::IntVect(0)), 0.0_rt);
}

//! The wall rate adds to the drag rate in the stability check
TEST_F(EBDragTest, wall_model_stability_limit)
{
    set_box();
    const amrex::Real z0 = 0.01_rt;
    {
        amrex::ParmParse pp("EBDragForcing");
        pp.add("drag_coefficient", 10.0_rt);
        pp.add("wall_model", std::string("log_law"));
        pp.add("wall_roughness_length", z0);
    }
    setup();
    auto& vel = sim().repo().get_field("velocity");
    vel.setVal(0.0_rt);
    const amrex::Real U = 1000.0_rt;
    vel.setVal(U, 0, 1, vel.num_grow()[0]);
    auto& src = sim().repo().declare_field("ebdrag_src", 3, 0);
    const kynema_sgf::pde::icns::EBDragForcing forcing(sim());
    // The largest rate is in the cells with b = 1/2 next to the faces y = 2.5
    // and z = 4.5 (h = 1/4), where u is tangential. They have no drag; the
    // linearized wall rate is 2 c U = 32.45 1/s, above the drag rate 10 1/s
    // of the solid cells.
    const amrex::Real rate =
        2.0_rt * log_law_coefficient(0.25_rt, z0, 1.0_rt) * U;
    EXPECT_NEAR(
        forcing.max_rate(0, kynema_sgf::FieldState::New), rate, rate * tol);
    // At U = 100 the solid cells set the rate: 10 1/s
    vel.setVal(100.0_rt, 0, 1, vel.num_grow()[0]);
    EXPECT_NEAR(
        forcing.max_rate(0, kynema_sgf::FieldState::New), 10.0_rt,
        10.0_rt * tol);
    vel.setVal(U, 0, 1, vel.num_grow()[0]);
    sim().time().delta_t() = 0.995_rt * 2.0_rt / rate;
    EXPECT_NO_THROW(forcing(0, kynema_sgf::FieldState::New, src(0)));
    sim().time().delta_t() = 1.001_rt * 2.0_rt / rate;
    EXPECT_THROW(
        forcing(0, kynema_sgf::FieldState::New, src(0)), std::runtime_error);
}

//! Wall-model inputs out of range abort with the input named
TEST_F(EBDragTest, wall_model_input_checks)
{
    set_box();
    setup();
    const auto expect_abort = [](const auto& fn, const std::string& msg) {
        try {
            fn();
            ADD_FAILURE() << "did not abort: " << msg;
        } catch (const std::runtime_error& e) {
            EXPECT_NE(std::string(e.what()).find(msg), std::string::npos)
                << e.what();
        }
    };
    const auto mom = [&]() {
        const kynema_sgf::pde::icns::EBDragForcing f(sim());
    };
    amrex::ParmParse pp("EBDragForcing");
    pp.add("wall_model", std::string("schumann"));
    expect_abort(mom, "EBDragForcing.wall_model must be none or log_law");
    pp.remove("wall_model");
    pp.add("wall_roughness_length", 0.01_rt);
    expect_abort(mom, "EBDragForcing.wall_roughness_length is used only");
    pp.remove("wall_roughness_length");
    pp.add("wall_model", std::string("log_law"));
    expect_abort(mom, "EBDragForcing.wall_roughness_length must be set");
    // dx = 1: z0 must lie in (0, 0.1)
    for (const amrex::Real z0 : {0.0_rt, -0.01_rt, 0.1_rt}) {
        pp.add("wall_roughness_length", z0);
        expect_abort(mom, "EBDragForcing.wall_roughness_length must be > 0");
        pp.remove("wall_roughness_length");
    }
    pp.add("wall_roughness_length", 0.099_rt);
    EXPECT_NO_THROW(mom());
    amrex::ParmParse pp_abl("ABL");
    pp_abl.add("kappa", 0.0_rt);
    expect_abort(mom, "ABL.kappa must be > 0");
    pp_abl.remove("kappa");
}

//! S = -min(Cd / (dz |u|), 10 / dz) (theta - T0) b, applied once
TEST_F(EBDragTest, temperature_source_constant)
{
    set_box();
    {
        amrex::ParmParse pp("EBDragTempForcing");
        pp.add("drag_coefficient", 1.0_rt);
        pp.add("soil_temperature", 300.0_rt);
    }
    const auto& blank = setup();
    auto& temp = sim().repo().declare_field("temperature", 1, 1);
    temp.setVal(310.0_rt);
    auto& vel = sim().repo().get_field("velocity");
    vel.setVal(0.0_rt);
    vel.setVal(13.0_rt, 0, 1, vel.num_grow()[0]);
    auto& src = sim().repo().declare_field("ebdrag_temp_src", 1, 0);
    src.setVal(0.0_rt);
    const kynema_sgf::pde::temperature::EBDragTempForcing forcing(sim());
    forcing(0, kynema_sgf::FieldState::New, src(0));
    // C = min(1 / 13, 10) = 1 / 13
    const amrex::Real err = max_error_scaled(
        src(0), blank(0), 1, {-10.0_rt / 13.0_rt, 0.0_rt, 0.0_rt});
    EXPECT_LT(err, tol);
    EXPECT_NEAR(utils::field_probe(src, 0, 4, 4, 3), -10.0_rt / 13.0_rt, tol);
    EXPECT_NEAR(
        utils::field_probe(src, 0, 2, 4, 3), -0.75_rt * 10.0_rt / 13.0_rt, tol);

    // At rest C = 10 / dz
    vel.setVal(0.0_rt);
    src.setVal(0.0_rt);
    forcing(0, kynema_sgf::FieldState::New, src(0));
    EXPECT_NEAR(utils::field_probe(src, 0, 4, 4, 3), -100.0_rt, 100.0_rt * tol);
}

//! Inverse-distance soil temperature from two points
TEST_F(EBDragTest, temperature_source_idw)
{
    set_box();
    // Points at the centers of cells (3, 4, 3) and (5, 4, 3)
    {
        amrex::ParmParse pp("EBDragTempForcing");
        pp.add("drag_coefficient", 1.0_rt);
        pp.add("use_idw_soil_temp_model", true);
        pp.addarr("idw_x", amrex::Vector<amrex::Real>{3.5_rt, 5.5_rt});
        pp.addarr("idw_y", amrex::Vector<amrex::Real>{4.5_rt, 4.5_rt});
        pp.addarr("idw_z", amrex::Vector<amrex::Real>{3.5_rt, 3.5_rt});
        pp.addarr("idw_temp", amrex::Vector<amrex::Real>{290.0_rt, 296.0_rt});
    }
    setup();
    auto& temp = sim().repo().declare_field("temperature", 1, 1);
    temp.setVal(300.0_rt);
    auto& vel = sim().repo().get_field("velocity");
    vel.setVal(0.0_rt); // C = 10 / dz = 10
    auto& src = sim().repo().declare_field("ebdrag_temp_src", 1, 0);
    src.setVal(0.0_rt);
    const kynema_sgf::pde::temperature::EBDragTempForcing forcing(sim());
    forcing(0, kynema_sgf::FieldState::New, src(0));
    // Cell (4, 4, 3) is 1 from both points: T0 = 293
    EXPECT_NEAR(utils::field_probe(src, 0, 4, 4, 3), -70.0_rt, 1000.0_rt * tol);
    // Cell (3, 4, 3) holds point 1: T0 = 290 to round-off
    EXPECT_NEAR(
        utils::field_probe(src, 0, 3, 4, 3), -100.0_rt,
        amrex::max(1.0e-6_rt, 1000.0_rt * tol));
    // Cell (4, 5, 3): d1 = d2 = sqrt(2): T0 = 293
    EXPECT_NEAR(utils::field_probe(src, 0, 4, 5, 3), -70.0_rt, 1000.0_rt * tol);
    // Cell (3, 4, 2): d1 = 1, d2 = sqrt(5)
    const amrex::Real w1 = 1.0_rt;
    const amrex::Real w2 = 1.0_rt / std::sqrt(5.0_rt);
    const amrex::Real T0 = ((w1 * 290.0_rt) + (w2 * 296.0_rt)) / (w1 + w2);
    EXPECT_NEAR(
        utils::field_probe(src, 0, 3, 4, 2), -10.0_rt * (300.0_rt - T0),
        1000.0_rt * tol);
}

//! Inputs out of range or removed abort with the input named
TEST_F(EBDragTest, input_checks)
{
    const auto expect_abort = [](const auto& fn, const std::string& msg) {
        try {
            fn();
            ADD_FAILURE() << "did not abort: " << msg;
        } catch (const std::runtime_error& e) {
            EXPECT_NE(std::string(e.what()).find(msg), std::string::npos)
                << e.what();
        }
    };
    // No geometry
    expect_abort([&]() { setup(); }, "eb2.geom_type must be set");
}

TEST_F(EBDragTest, input_checks_all_regular)
{
    {
        amrex::ParmParse pp("eb2");
        pp.add("geom_type", std::string("all_regular"));
    }
    try {
        setup();
        ADD_FAILURE() << "did not abort";
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("all_regular"), std::string::npos)
            << e.what();
    }
}

TEST_F(EBDragTest, input_checks_torus)
{
    {
        amrex::ParmParse pp("eb2");
        pp.add("geom_type", std::string("torus"));
    }
    try {
        setup();
        ADD_FAILURE() << "did not abort";
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("parser"), std::string::npos)
            << e.what();
    }
}

TEST_F(EBDragTest, input_checks_sources)
{
    set_box();
    setup();
    sim().repo().declare_field("temperature", 1, 1);
    const auto expect_abort = [](const auto& fn, const std::string& msg) {
        try {
            fn();
            ADD_FAILURE() << "did not abort: " << msg;
        } catch (const std::runtime_error& e) {
            EXPECT_NE(std::string(e.what()).find(msg), std::string::npos)
                << e.what();
        }
    };
    const auto mom = [&]() {
        const kynema_sgf::pde::icns::EBDragForcing f(sim());
    };
    const auto tmp = [&]() {
        const kynema_sgf::pde::temperature::EBDragTempForcing f(sim());
    };
    {
        amrex::ParmParse pp("EBDragForcing");
        pp.add("drag_coefficient", -1.0_rt);
        expect_abort(mom, "EBDragForcing.drag_coefficient");
        pp.remove("drag_coefficient");
        pp.add("bc_forcing_time_factor", 5.0_rt);
        expect_abort(mom, "EBDragForcing.bc_forcing_time_factor");
        pp.remove("bc_forcing_time_factor");
    }
    amrex::ParmParse pp("EBDragTempForcing");
    pp.add("drag_coefficient", -1.0_rt);
    expect_abort(tmp, "EBDragTempForcing.drag_coefficient");
    pp.remove("drag_coefficient");
    pp.add("soil_temperature", 0.0_rt);
    expect_abort(tmp, "EBDragTempForcing.soil_temperature");
    pp.remove("soil_temperature");
    for (const std::string key :
         {"bc_forcing_time_factor", "use_heatflux_model", "surface_heatflux",
          "thermal_conductivity", "boundary_layer_height"}) {
        pp.add(key, 1.0_rt);
        expect_abort(tmp, "EBDragTempForcing." + key);
        pp.remove(key);
    }
    pp.addarr("idw_x", amrex::Vector<amrex::Real>{1.0_rt});
    expect_abort(tmp, "use_idw_soil_temp_model = true");
    pp.add("use_idw_soil_temp_model", true);
    pp.addarr("idw_y", amrex::Vector<amrex::Real>{1.0_rt, 2.0_rt});
    pp.addarr("idw_z", amrex::Vector<amrex::Real>{1.0_rt});
    pp.addarr("idw_temp", amrex::Vector<amrex::Real>{300.0_rt});
    expect_abort(tmp, "same length");
    pp.remove("idw_y");
    pp.addarr("idw_y", amrex::Vector<amrex::Real>{1.0_rt});
    pp.add("soil_temperature", 300.0_rt);
    expect_abort(tmp, "EBDragTempForcing.soil_temperature is not used");
    pp.remove("soil_temperature");
    pp.remove("idw_temp");
    pp.addarr("idw_temp", amrex::Vector<amrex::Real>{-1.0_rt});
    expect_abort(tmp, "EBDragTempForcing.idw_temp");
}

//! The explicit sources abort where their update factor reaches -1
TEST_F(EBDragTest, explicit_stability_limit)
{
    set_box();
    {
        amrex::ParmParse pp("EBDragForcing");
        pp.add("drag_coefficient", 10.0_rt);
    }
    setup();
    sim().repo().declare_field("temperature", 1, 1).setVal(300.0_rt);
    sim().repo().get_field("velocity").setVal(0.0_rt);
    auto& src_u = sim().repo().declare_field("ebdrag_src", 3, 0);
    auto& src_t = sim().repo().declare_field("ebdrag_temp_src", 1, 0);
    const kynema_sgf::pde::icns::EBDragForcing mom(sim());
    const kynema_sgf::pde::temperature::EBDragTempForcing tmp(sim());
    // Momentum: (Cd / dz) dt = 10 dt; temperature: (10 / dz) dt = 10 dt
    sim().time().delta_t() = 0.199_rt;
    EXPECT_NO_THROW(mom(0, kynema_sgf::FieldState::New, src_u(0)));
    EXPECT_NO_THROW(tmp(0, kynema_sgf::FieldState::New, src_t(0)));
    sim().time().delta_t() = 0.2_rt;
    EXPECT_THROW(
        mom(0, kynema_sgf::FieldState::New, src_u(0)), std::runtime_error);
    EXPECT_THROW(
        tmp(0, kynema_sgf::FieldState::New, src_t(0)), std::runtime_error);
}

} // namespace kynema_sgf_tests
