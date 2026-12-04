#include "ks_test_utils/AmrexTest.H"
#include "src/utilities/trig_ops.H"
#include "src/core/vs/vector_space.H"
#include "src/wind_energy/actuator/actuator_utils.H"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include "AMReX_ParmParse.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace act = ::kynema_sgf::actuator::utils;
namespace vs = ::kynema_sgf::vs;
namespace utils = ::kynema_sgf::utils;

namespace kynema_sgf_tests::kynema_sgf {
namespace {

TEST(CylindricalTransformation, distances_on_z_aligned_circle)
{
    const vs::Vector p1{0, 2, 1};
    const vs::Vector p2{1, 0, 0};
    const vs::Vector normal{0, 0, 1};
    const vs::Vector origin{0, 0, 0};

    auto d = act::delta_pnts_cyl(origin, normal, p1, p2);
    EXPECT_DOUBLE_EQ(1.0_rt, d[0]);
    EXPECT_DOUBLE_EQ(utils::half_pi(), d[1]);
    EXPECT_DOUBLE_EQ(1.0_rt, d[2]);
}

TEST(CylindricalTransformation, returns_correct_radius_when_origin_is_a_point)
{
    const vs::Vector p2{0, 1, 0};
    const vs::Vector normal{0, 0, 1};
    const vs::Vector origin{0, 0, 0};
    const vs::Vector p1(origin);

    auto d = act::delta_pnts_cyl(origin, normal, p1, p2);
    EXPECT_DOUBLE_EQ(1.0_rt, d[0]);
    // theta will be ill defined
    EXPECT_DOUBLE_EQ(0.0_rt, d[2]);
}

TEST(CylindricalTransformation, distances_on_shifted_circle)
{
    const vs::Vector p1{1, 3, 2};
    const vs::Vector p2{2, 1, 1};
    const vs::Vector normal{0, 0, 1};
    const vs::Vector origin{1, 1, 1};

    auto d = act::delta_pnts_cyl(origin, normal, p1, p2);
    EXPECT_DOUBLE_EQ(1.0_rt, d[0]);
    EXPECT_DOUBLE_EQ(utils::half_pi(), d[1]);
    EXPECT_DOUBLE_EQ(1.0_rt, d[2]);
}

vs::Vector rotation(const vs::Vector& angles, const vs::Vector& data)
{
    const vs::Tensor rotMatrix =
        vs::xrot(angles.x()) & vs::yrot(angles.y()) & vs::zrot(angles.z());
    return data & rotMatrix;
}

TEST(CylindricalTransformation, distances_on_rotated_circle)
{
    const vs::Vector p1{0, 2, 1};
    const vs::Vector p2{1, 0, 0};
    const vs::Vector normal{0, 0, 1};
    const vs::Vector origin{0, 0, 0};
    const vs::Vector angles{45, -80, 10};

    auto newNormal = rotation(angles, normal);
    auto np1 = rotation(angles, p1);
    auto np2 = rotation(angles, p2);

    auto d = act::delta_pnts_cyl(origin, newNormal, np1, np2);
    EXPECT_DOUBLE_EQ(1.0_rt, d[0]);
    EXPECT_DOUBLE_EQ(utils::half_pi(), d[1])
        << "angle in degress: " << utils::degrees(d[1]);
    EXPECT_NEAR(1.0_rt, d[2], std::numeric_limits<float>::epsilon() * 1.0e1_rt);
}

TEST(CylindricalTransformation, distances_on_rotated_shifted_circle)
{
    // for this test we define the points relative to the origin to make
    // it easier to use an analytic solution
    const vs::Vector p1{0, 2, 1};
    const vs::Vector p2{1, 0, 0};
    const vs::Vector normal{0, 0, 1};
    const vs::Vector origin{5, 5, 5};
    const vs::Vector angles{45, -80, 10};

    // perform rotations about the Cartesian coordinate system origin to define
    // a new normal and points relative to that normal then add the origin to
    // shift the point locations relative to the origin
    auto newNormal = rotation(angles, normal);
    auto np1 = rotation(angles, p1) + origin;
    auto np2 = rotation(angles, p2) + origin;

    auto d = act::delta_pnts_cyl(origin, newNormal, np1, np2);
    EXPECT_NEAR(
        1.0_rt, d[0], std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt);
    EXPECT_NEAR(
        utils::half_pi(), d[1],
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt)
        << "angle in degress: " << utils::degrees(d[1]);
    EXPECT_NEAR(
        1.0_rt, d[2], std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt);
}

TEST(OpenFASTInputFileRoot, absolute_path_without_extension)
{
    const std::string fast_inp_t1 =
        std::filesystem::weakly_canonical(
            std::filesystem::current_path() / "fast_inp" / "T1")
            .string();
    EXPECT_EQ(act::input_file_root("fast_inp/T1.fst"), fast_inp_t1);
    EXPECT_EQ(
        act::input_file_root("./fast_inp/../fast_inp/T1.fst"), fast_inp_t1);
    // Only the last extension goes, not the dots of the directories
    EXPECT_EQ(act::input_file_root("/a/b.c/T1.v5.fst"), "/a/b.c/T1.v5");
}

TEST(OpenFASTInputFileRoot, path_through_a_link)
{
    // OpenFAST writes the outputs of both spellings to the same files
    namespace fs = std::filesystem;
    const fs::path dir = fs::current_path() / "openfast_input_file_root_test";
    fs::remove_all(dir);
    fs::create_directories(dir / "inputs");
    fs::create_directory_symlink(dir / "inputs", dir / "link");
    EXPECT_EQ(
        act::input_file_root((dir / "link" / "T1.fst").string()),
        act::input_file_root((dir / "inputs" / "T1.fst").string()));
    EXPECT_EQ(
        act::input_file_root((dir / "link" / "T1.fst").string()),
        (fs::canonical(dir / "inputs") / "T1").string());

    // A file that links to another keeps its own name: OpenFAST writes the
    // outputs of T1.fst -> T0.fst to T1.*
    std::ofstream(dir / "inputs" / "T0.fst") << "OpenFAST input\n";
    fs::create_symlink("T0.fst", dir / "inputs" / "T1.fst");
    EXPECT_EQ(
        act::input_file_root((dir / "inputs" / "T1.fst").string()),
        (fs::canonical(dir / "inputs") / "T1").string());
    const amrex::Vector<std::string> input_files{
        (dir / "inputs" / "T0.fst").string(),
        (dir / "inputs" / "T1.fst").string()};
    EXPECT_TRUE(act::input_file_root_is_unique(input_files, 0));
    EXPECT_TRUE(act::input_file_root_is_unique(input_files, 1));
    fs::remove_all(dir);
}

TEST(OpenFASTInputFileRoot, unique_root)
{
    const amrex::Vector<std::string> input_files{"T0.fst",   "fast_inp/T1.fst",
                                                 "./T0.fst", "",
                                                 "T0.dat",   "fast_inp/T5.fst"};
    // T0.fst, ./T0.fst and T0.dat share the root T0
    EXPECT_FALSE(act::input_file_root_is_unique(input_files, 0));
    EXPECT_TRUE(act::input_file_root_is_unique(input_files, 1));
    EXPECT_FALSE(act::input_file_root_is_unique(input_files, 2));
    EXPECT_FALSE(act::input_file_root_is_unique(input_files, 3));
    EXPECT_FALSE(act::input_file_root_is_unique(input_files, 4));
    EXPECT_TRUE(act::input_file_root_is_unique(input_files, 5));
    EXPECT_FALSE(act::input_file_root_is_unique(input_files, 6));
    EXPECT_FALSE(act::input_file_root_is_unique(input_files, -1));
}

class ActuatorInputStringsTest : public AmrexTest
{};

//! Labels and prefixes as Actuator::pre_init_actions reads them
TEST_F(ActuatorInputStringsTest, openfast_input_files_of_the_labels)
{
    {
        amrex::ParmParse pp("Actuator");
        pp.addarr("labels", amrex::Vector<std::string>{"T0", "T1", "T2", "D0"});
        pp.add("type", std::string("TurbineFastLine"));
        pp.add(
            "TurbineFastLine.openfast_input_file", std::string("shared.fst"));
        pp.add("T1.openfast_input_file", std::string("T1.fst"));
        pp.add("T2.type", std::string("TurbineFastDisk"));
        pp.add("T2.openfast_input_file", std::string("./shared.fst"));
        pp.add("D0.type", std::string("UniformCtDisk"));
        pp.add("D0.openfast_input_file", std::string("D0.fst"));
    }
    const auto input_files = act::actuator_input_strings(
        {"TurbineFastLine", "TurbineFastDisk"}, "openfast_input_file");
    ASSERT_EQ(static_cast<int>(input_files.size()), 4);
    EXPECT_EQ(input_files[0], "shared.fst");
    EXPECT_EQ(input_files[1], "T1.fst");
    EXPECT_EQ(input_files[2], "./shared.fst");
    EXPECT_EQ(input_files[3], "");
    // OpenFAST gets id 0 only for T1: T0 and T2 keep their ids and .T<id>
    EXPECT_FALSE(act::input_file_root_is_unique(input_files, 0));
    EXPECT_TRUE(act::input_file_root_is_unique(input_files, 1));
    EXPECT_FALSE(act::input_file_root_is_unique(input_files, 2));
    EXPECT_FALSE(act::input_file_root_is_unique(input_files, 3));
}

TEST_F(ActuatorInputStringsTest, no_labels)
{
    EXPECT_TRUE(
        act::actuator_input_strings(
            {"TurbineFastLine", "TurbineFastDisk"}, "openfast_input_file")
            .empty());
}

} // namespace
} // namespace kynema_sgf_tests::kynema_sgf
