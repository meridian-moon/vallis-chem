/// Rejection tests for every validation throw site added in Phase 1.
///
/// Named test_input_validation to avoid confusion with the unrelated
/// tests/python/test_validation.py, which validates scores against reference
/// data.
#include <gtest/gtest.h>
#include <array>
#include <cmath>
#include <limits>
#include <string>

#include <oegrid.h>

#include "vallis/chem/grid/error.h"
#include "vallis/chem/grid/grid.h"
#include "vallis/chem/grid/unit_cell.h"

using namespace vallis::chem::grid;

// ---- Acceptance tests: valid cells must pass ----

TEST(CellValidationTest, AcceptsWellFormedCells) {
    // Cubic
    EXPECT_NO_THROW(UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0));
    // Orthorhombic
    EXPECT_NO_THROW(UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0));
    // Monoclinic
    EXPECT_NO_THROW(UnitCell(20.0, 25.0, 30.0, 90.0, 105.0, 90.0));
    // Hexagonal
    EXPECT_NO_THROW(UnitCell(10.0, 10.0, 15.0, 90.0, 90.0, 120.0));
    // Rhombohedral
    EXPECT_NO_THROW(UnitCell(10.0, 10.0, 10.0, 80.0, 80.0, 80.0));
    // Triclinic
    EXPECT_NO_THROW(UnitCell(10.0, 10.0, 10.0, 60.0, 70.0, 80.0));
}

TEST(CellValidationTest, AcceptsNearDegenerateTriclinic) {
    // The most degenerate realistic triclinic tested (angles 30/30/40 degrees,
    // radicand 0.062) must not be refused by the MIN_RADICAND floor.
    EXPECT_NO_THROW(UnitCell(30.0, 30.0, 40.0, 30.0, 30.0, 40.0));
}

// ---- Rejection tests via mutation: exercise the free function ----
// The parameterized constructor itself validates, so calling
// validate_cell(UnitCell(...)) never enters the free function -- the
// constructor throws while the argument is being evaluated. These tests
// construct a valid cell, mutate it to a bad state, then assert validate_cell
// throws. This proves the free function itself works, which is load-bearing
// for DensityCalculator's second check and for the geometry readers.

TEST(CellValidationTest, RejectsNonPositiveLengthsViaMutation) {
    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.a = 0.0;
    EXPECT_THROW(validate_cell(cell), CellError);

    cell = UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.b = -1.0;
    EXPECT_THROW(validate_cell(cell), CellError);

    cell = UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.c = 0.0;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsNonFiniteLengthsViaMutation) {
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    const double inf_value = std::numeric_limits<double>::infinity();

    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.a = nan_value;
    EXPECT_THROW(validate_cell(cell), CellError);

    cell = UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.b = inf_value;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsAnglesOutsideTheOpenIntervalViaMutation) {
    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.alpha = 0.0;
    EXPECT_THROW(validate_cell(cell), CellError);

    cell = UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.alpha = 180.0;
    EXPECT_THROW(validate_cell(cell), CellError);

    cell = UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.beta = -10.0;
    EXPECT_THROW(validate_cell(cell), CellError);

    // cos(200) == cos(160), so the radicand test alone would let this through.
    cell = UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.gamma = 200.0;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsAngleTriplesWithNoRealLatticeViaMutation) {
    // Each angle is individually in range, but no cell has this geometry.
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.alpha = cell.beta = cell.gamma = 150.0;
    EXPECT_THROW(validate_cell(cell), CellError);

    cell = UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.alpha = cell.beta = 20.0;
    cell.gamma = 150.0;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsNearDegenerateImpossibleTriples) {
    // F1: impossible cells whose radicand rounds to a small positive value due
    // to floating-point noise. These were accepted before the MIN_RADICAND floor.
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.alpha = cell.beta = 0.5;
    cell.gamma = 1.0000000010000001;
    EXPECT_THROW(validate_cell(cell), CellError);

    cell = UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.alpha = cell.beta = 0.001;
    cell.gamma = 0.002000001;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsUnderflowCell) {
    // F2: finite positive lengths that underflow a*b*c to zero, producing NaN
    // from the transforms. The volume check catches this.
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.a = cell.b = cell.c = 1e-200;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsOverflowCell) {
    // F2: lengths so large that a*b*c overflows to infinity.
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.a = cell.b = cell.c = 1e200;
    EXPECT_THROW(validate_cell(cell), CellError);
}

// ---- Constructor tests ----

TEST(CellValidationTest, ParameterizedConstructorRejectsBadInputImmediately) {
    // The parameterized constructor calls validate_cell, so bad input is
    // rejected at construction time.
    EXPECT_THROW(UnitCell(0.0, 25.0, 30.0, 90.0, 90.0, 90.0), CellError);
    EXPECT_THROW(UnitCell(10.0, 10.0, 10.0, 150.0, 150.0, 150.0), CellError);
    EXPECT_THROW(UnitCell(1e-200, 1e-200, 1e-200, 90.0, 90.0, 90.0), CellError);
}

TEST(CellValidationTest, DefaultConstructionStillWorks) {
    // A default cell is all zeros and would fail validate_cell. That is why
    // validation lives in a free function called at consumption points rather
    // than unconditionally in every constructor.
    EXPECT_NO_THROW(UnitCell{});
}

// ---- Reader validation (F3) ----

TEST(CellValidationTest, GeometryReadersValidateBeforeComputing) {
    // F3: Volume(), OrthogonalizationMatrix(), and DeorthogonalizationMatrix()
    // are consumption points and must validate. A cell can be invalidated after
    // construction (members are public), so readers must check.
    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.a = 0.0;

    EXPECT_THROW(static_cast<void>(cell.Volume()), CellError);
    EXPECT_THROW(static_cast<void>(cell.OrthogonalizationMatrix()), CellError);
    EXPECT_THROW(static_cast<void>(cell.DeorthogonalizationMatrix()), CellError);

    // CartesianToFractional delegates to DeorthogonalizationMatrix, so it is
    // covered transitively.
    EXPECT_THROW(static_cast<void>(cell.CartesianToFractional(1.0, 2.0, 3.0)), CellError);
}

TEST(CellValidationTest, DefaultConstructedCellThrowsFromReaders) {
    // A default-constructed cell has a=b=c=0, which is invalid. The readers
    // must reject it.
    UnitCell cell{};
    EXPECT_THROW(static_cast<void>(cell.Volume()), CellError);
    EXPECT_THROW(static_cast<void>(cell.OrthogonalizationMatrix()), CellError);
    EXPECT_THROW(static_cast<void>(cell.DeorthogonalizationMatrix()), CellError);
}

// ---- Matrix denominator overflow (F2 round 2) ----

TEST(CellValidationTest, RejectsOrthogonalizationMatrixOverflow) {
    // Fix round 2: a*b underflows to zero but large c rescues the volume,
    // leaving vol/(a*b*sg) = inf in the orthogonalization matrix.
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.a = cell.b = 3.16228e-162;
    cell.c = 1e280;
    cell.gamma = 0.002;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsDeorthogonalizationMatrixOverflow) {
    // Fix round 2: subnormal a with large b*c causes b*c/vol to overflow
    // in the deorthogonalization matrix even though vol is finite.
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.a = 1e-310;
    cell.b = cell.c = 1e155;
    EXPECT_THROW(validate_cell(cell), CellError);
}

// ---- Condition-number bound for coordinate conversion (F5 round 3/5) ----

TEST(CellValidationTest, RejectsWorstRoundTripCorruption) {
    // Extreme length ratios can produce finite matrix entries yet return
    // catastrophically wrong coordinates. This cell has condition number
    // ~1e308 (one row sum overflows to inf), far exceeding the threshold.
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.a = 1e-20;
    cell.b = 1e-300;
    cell.c = 1e20;
    cell.beta = 105.0;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsCaseThatIdentityCheckMisses) {
    // The proposed deortho*ortho identity check cannot distinguish this cell
    // from a valid hexagonal cell (both have identity error 1.11e-16). The
    // condition-number bound catches it (kappa ~1e308, row sum overflows).
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.a = 1e-200;
    cell.b = cell.c = 1e120;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsExtremeLengthRatioFlaggedByReview) {
    // Interior point (0.25, 0.5, 0.75) round-trips to (-1.66e+276, 0.5, 0.75)
    // while basis vectors round-trip cleanly, which is why deortho*ortho
    // identity check and earlier measurements missed this. Condition number
    // bound catches all cases regardless of which points are probed.
    EXPECT_THROW(UnitCell(1e-308, 1.0, 1.0, 90.0, 90.0, 90.0), CellError);
}

TEST(CellValidationTest, RejectsCellWithExactProbeButWrongInterior) {
    // Fix round 5: short-mantissa probes are structurally blind to catastrophic
    // cancellation. This cell's (0.25, 0.5, 0.75) round trip is *exact* while
    // (0.172..., 0.985..., 0.604...) comes back as (0.125, ...), error 0.047.
    // The probe was chosen as exact binary fractions for reproducibility, which
    // is exactly why it cannot see low-order bit destruction. Condition number
    // is 5.74e226, far exceeding threshold.
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.a = 7.241769560140648e110;
    cell.b = 7.532447449398725e125;
    cell.c = 1.9046765643114865e-101;
    cell.alpha = 63.52960342238751;
    cell.beta = 43.63896561425281;
    cell.gamma = 71.17433010912423;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, RejectsWorstProbeEscape) {
    // Fix round 5: worst escape from the round-trip probe in a 120k-cell sweep.
    // Probe accepted it while another interior point came back with absolute
    // error 1.227. Condition number 1.77e201 exceeds threshold.
    UnitCell cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0);
    cell.a = 4.73235506481289e135;
    cell.b = 5.588102857699266e-66;
    cell.c = 2.913459289783779e-50;
    cell.alpha = 136.82442378774567;
    cell.beta = 98.94351481288861;
    cell.gamma = 90.04905757433274;
    EXPECT_THROW(validate_cell(cell), CellError);
}

TEST(CellValidationTest, AcceptsLegitimateExtremes) {
    // Fix round 5: pin the condition-number threshold from below. A thin plate
    // (kappa 500) and a ribosome cell (kappa 3.79) are legitimate despite being
    // at the extreme end of the plausible range. Neither may be refused.
    EXPECT_NO_THROW(UnitCell(2.0, 2.0, 1000.0, 90.0, 90.0, 90.0));
    EXPECT_NO_THROW(UnitCell(500.0, 500.0, 1200.0, 90.0, 90.0, 120.0));
}

TEST(CellValidationTest, AcceptsPhysicalRangeEnds) {
    // 1 Angstrom and 3000 Angstrom cubes span the physically plausible range
    // (small molecules to large virus assemblies). Neither may be refused.
    EXPECT_NO_THROW(UnitCell(1.0, 1.0, 1.0, 90.0, 90.0, 90.0));
    EXPECT_NO_THROW(UnitCell(3000.0, 3000.0, 3000.0, 90.0, 90.0, 90.0));
}

// ---- Inverse-residual bound for coordinate conversion (F5 round 6) ----

TEST(CellValidationTest, RejectsSubnormalVolumeThatBreaksTheInverse) {
    // The condition number is only meaningful when the deorthogonalization
    // matrix really is the inverse of the orthogonalization matrix. Here the
    // volume is subnormal at 8.1e-322 (about seven bits of precision), and
    // every deorthogonalization entry divides by it, so the "inverse" inherits
    // the volume's ~0.6% relative error. kappa reads a healthy 2.37 because it
    // is computed from a matrix that is not the inverse, while deortho*ortho
    // sits 1.38e-3 off the identity and (0.25, 0.5, 0.75) round-trips with
    // error 1.03e-3. Only the residual check sees this.
    EXPECT_THROW(UnitCell(1e-107, 1e-107, 1e-107, 60.0, 70.0, 80.0), CellError);
}

TEST(CellValidationTest, AcceptsUsableCellWithSubnormalVolume) {
    // Pin the residual threshold from below, and guard against anyone later
    // "simplifying" the fix into a subnormal-volume rejection. This cell's
    // volume is 8.138e-316 — also deeply subnormal — yet it round-trips to
    // 5e-11 and is perfectly usable. The check gates on usability, not on
    // subnormality.
    EXPECT_NO_THROW(UnitCell(1e-105, 1e-105, 1e-105, 60.0, 70.0, 80.0));
}

// ---- Per-axis grid geometry derivation (spec §2.2, §4.4) ----

namespace {

/// A skew grid with the given dimensions and an orthorhombic cell whose edges
/// give a 1.0 A node interval on every axis.
OESystem::OESkewGrid MakeSkewGrid(const unsigned int nx, const unsigned int ny,
                                  const unsigned int nz) {
    OESystem::OESkewGrid grid;
    EXPECT_TRUE(grid.SetDim(nx, ny, nz));
    EXPECT_TRUE(grid.SetUnitCell(static_cast<float>(nx), static_cast<float>(ny),
                                 static_cast<float>(nz), 90.0f, 90.0f, 90.0f, nx, ny, nz));
    EXPECT_TRUE(grid.SetMid(0.0f, 0.0f, 0.0f));
    return grid;
}

} // namespace

TEST(GridParamsDerivation, RejectsAnAxisWithASingleNode) {
    // Check 1: one node on an axis leaves no interval to measure.
    const OESystem::OESkewGrid grid = MakeSkewGrid(4u, 4u, 1u);
    EXPECT_THROW(get_grid_params(grid), GridError);
    try {
        get_grid_params(grid);
        FAIL() << "expected GridError";
    } catch (const GridError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("axis z"), std::string::npos) << what;
        EXPECT_NE(what.find('1'), std::string::npos) << what;
    }
}

TEST(GridParamsDerivation, RejectsANonFiniteNodeCoordinate) {
    // Check 3: a zero a-edge makes the cell matrix singular, and every node
    // coordinate comes back NaN. ElementToSpatialCoord still reports success,
    // so the finiteness test is what catches this, not the return value.
    OESystem::OESkewGrid grid;
    ASSERT_TRUE(grid.SetDim(4u, 4u, 4u));
    grid.SetUnitCell(0.0f, 4.0f, 4.0f, 90.0f, 90.0f, 90.0f, 4u, 4u, 4u);
    grid.SetMid(0.0f, 0.0f, 0.0f);

    // Assert the state the check needs, so a future toolkit that rejects the
    // degenerate cell fails here with a readable message rather than below.
    float x = 0.0f, y = 0.0f, z = 0.0f;
    ASSERT_TRUE(grid.ElementToSpatialCoord(0u, x, y, z));
    ASSERT_FALSE(std::isfinite(x));

    EXPECT_THROW(get_grid_params(grid), GridError);
    try {
        get_grid_params(grid);
        FAIL() << "expected GridError";
    } catch (const GridError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("non-finite"), std::string::npos) << what;
        EXPECT_NE(what.find("element 0"), std::string::npos) << what;
    }
}

TEST(GridParamsDerivation, RejectsAZeroDerivedNodeInterval) {
    // Check 5: a 1e-30 A a-edge is small enough that all four x nodes round to
    // the same float, so the x span is exactly zero -- but the coordinates stay
    // finite, so check 3 does not fire. The off-axis leak is ~1e-15, four orders
    // under the 1e-4 limit, so check 4 does not fire either.
    OESystem::OESkewGrid grid;
    ASSERT_TRUE(grid.SetDim(4u, 4u, 4u));
    grid.SetUnitCell(1e-30f, 4.0f, 4.0f, 90.0f, 90.0f, 90.0f, 4u, 4u, 4u);
    grid.SetMid(0.0f, 0.0f, 0.0f);

    float x0 = 0.0f, y0 = 0.0f, z0 = 0.0f;
    float xf = 0.0f, yf = 0.0f, zf = 0.0f;
    ASSERT_TRUE(grid.ElementToSpatialCoord(0u, x0, y0, z0));
    ASSERT_TRUE(grid.ElementToSpatialCoord(3u, xf, yf, zf));
    ASSERT_TRUE(std::isfinite(x0));
    ASSERT_EQ(x0, xf) << "the x span must be exactly zero for this to reach check 5";

    EXPECT_THROW(get_grid_params(grid), GridError);
    try {
        get_grid_params(grid);
        FAIL() << "expected GridError";
    } catch (const GridError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("axis x"), std::string::npos) << what;
        EXPECT_NE(what.find("finite and positive"), std::string::npos) << what;
    }
}

// Derivation check 2 (ElementToSpatialCoord returning false) has no test.
//   - It is the only one of the five with no reachable public construction.
//   - Probed against OpenEye 2026.1.0: the call returned true on a default
//     1x1x1 grid, on a well-formed 4x4x4, and on both degenerate grids above --
//     including the one whose coordinates are all NaN. (Task 1 report.)
//   - The check stays in get_grid_params because a grid arriving from a reader
//     rather than from the setters, or a future toolkit release, could reach it.

TEST(GridParamsDerivation, RejectsANonAxisAlignedCell) {
    // Check 4: a 60-degree gamma tilts the b axis into x, so a per-axis
    // spacing cannot describe the sampling.
    OESystem::OESkewGrid grid;
    ASSERT_TRUE(grid.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(grid.SetUnitCell(10.0f, 10.0f, 10.0f, 90.0f, 90.0f, 60.0f, 10u, 10u, 10u));
    ASSERT_TRUE(grid.SetMid(0.0f, 0.0f, 0.0f));
    EXPECT_THROW(get_grid_params(grid), CellError);
    try {
        get_grid_params(grid);
        FAIL() << "expected CellError";
    } catch (const CellError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("axis y"), std::string::npos) << what;
        EXPECT_NE(what.find("into x"), std::string::npos) << what;
    }
}

TEST(GridParamsDerivation, ReportsTheFirstFailingCheckNotTheLast) {
    // A default-constructed grid is 1x1x1, so it fails check 1 on every axis;
    // it would also fail check 5, because a zero span over zero intervals
    // derives a NaN spacing. The check-1 message is the one that must surface.
    const OESystem::OESkewGrid grid;
    try {
        get_grid_params(grid);
        FAIL() << "expected GridError";
    } catch (const GridError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("axis x"), std::string::npos) << what;
        EXPECT_NE(what.find("at least 2 nodes"), std::string::npos) << what;
    }
}

TEST(SameGridGeometry, TrueForTwoGridsWithTheSameSampling) {
    const OESystem::OESkewGrid lhs = MakeSkewGrid(4u, 5u, 6u);
    const OESystem::OESkewGrid rhs = MakeSkewGrid(4u, 5u, 6u);
    EXPECT_TRUE(same_grid_geometry(lhs, rhs));
}

TEST(SameGridGeometry, FalseWhenADimensionDiffers) {
    const OESystem::OESkewGrid lhs = MakeSkewGrid(4u, 5u, 6u);
    const OESystem::OESkewGrid rhs = MakeSkewGrid(4u, 5u, 7u);
    EXPECT_FALSE(same_grid_geometry(lhs, rhs));
}

TEST(SameGridGeometry, ThrowsRatherThanReportingDifferentForAnUnderivableGrid) {
    // Both operands go through get_grid_params, so a grid whose geometry cannot
    // be derived is an error rather than a "these differ" answer. This is the
    // documented departure from OEGridSameGeometry, which returned false.
    const OESystem::OESkewGrid lhs = MakeSkewGrid(4u, 5u, 6u);
    const OESystem::OESkewGrid rhs; // default-constructed: 1x1x1
    EXPECT_THROW(same_grid_geometry(lhs, rhs), GridError);
}

TEST(SameGridGeometry, TrueForOriginDifferenceBelowRelativeTolerance) {
    // The two mids differ by one representable step near 50: 50.00002f is the
    // float 50.0000190734863, and the derivation carries that rigidly to the
    // node origins at 45.5 and 45.5000190734863. The resulting 1.907e-5 A gap
    // sits strictly between the two tolerance regimes -- 19.1x over an absolute
    // 1e-6, and 2.4x inside the relative 1e-6 * 45.5 = 4.55e-5. Measured, not
    // derived: an absolute comparison reports these two grids as different.
    OESystem::OESkewGrid lhs;
    ASSERT_TRUE(lhs.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(lhs.SetUnitCell(10.0f, 10.0f, 10.0f, 90.0f, 90.0f, 90.0f, 10u, 10u, 10u));
    ASSERT_TRUE(lhs.SetMid(50.0f, 0.0f, 0.0f));

    OESystem::OESkewGrid rhs;
    ASSERT_TRUE(rhs.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(rhs.SetUnitCell(10.0f, 10.0f, 10.0f, 90.0f, 90.0f, 90.0f, 10u, 10u, 10u));
    ASSERT_TRUE(rhs.SetMid(50.00002f, 0.0f, 0.0f));

    EXPECT_TRUE(same_grid_geometry(lhs, rhs));
}

TEST(SameGridGeometry, FalseWhenOnlyNodeOriginDiffers) {
    // Two grids with identical dims and cells, mids at (0,0,0) and (5,0,0).
    // This proves the origin comparison at src/Grid.cpp:189 is reachable: dims,
    // spacings match, but origins differ by 5 A (far outside any tolerance).
    OESystem::OESkewGrid lhs;
    ASSERT_TRUE(lhs.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(lhs.SetUnitCell(10.0f, 10.0f, 10.0f, 90.0f, 90.0f, 90.0f, 10u, 10u, 10u));
    ASSERT_TRUE(lhs.SetMid(0.0f, 0.0f, 0.0f));

    OESystem::OESkewGrid rhs;
    ASSERT_TRUE(rhs.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(rhs.SetUnitCell(10.0f, 10.0f, 10.0f, 90.0f, 90.0f, 90.0f, 10u, 10u, 10u));
    ASSERT_TRUE(rhs.SetMid(5.0f, 0.0f, 0.0f));

    const GridParams a = get_grid_params(lhs);
    const GridParams b = get_grid_params(rhs);

    // Assert preconditions: dims and spacings match, origins differ substantially.
    ASSERT_EQ(a.x_dim, b.x_dim);
    ASSERT_EQ(a.y_dim, b.y_dim);
    ASSERT_EQ(a.z_dim, b.z_dim);
    ASSERT_DOUBLE_EQ(a.x_spacing, b.x_spacing);
    ASSERT_DOUBLE_EQ(a.y_spacing, b.y_spacing);
    ASSERT_DOUBLE_EQ(a.z_spacing, b.z_spacing);
    ASSERT_GT(std::abs(a.x_origin - b.x_origin), 1.0);

    EXPECT_FALSE(same_grid_geometry(lhs, rhs));
}

TEST(SameGridGeometry, FalseWhenOnlyCellParametersDiffer) {
    // Two grids with identical dims and mid, cells with a-edge 10 vs 20 and
    // matching divisions (10 vs 20). This keeps the x node interval at 1.0 A
    // for both grids, and with the same mid and dims the node origins coincide
    // too. Dims, spacings, origins all match; only cell a differs (10 vs 20).
    // This proves the cell-parameter comparison at src/Grid.cpp:197 is reachable.
    OESystem::OESkewGrid lhs;
    ASSERT_TRUE(lhs.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(lhs.SetUnitCell(10.0f, 10.0f, 10.0f, 90.0f, 90.0f, 90.0f, 10u, 10u, 10u));
    ASSERT_TRUE(lhs.SetMid(0.0f, 0.0f, 0.0f));

    OESystem::OESkewGrid rhs;
    ASSERT_TRUE(rhs.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(rhs.SetUnitCell(20.0f, 10.0f, 10.0f, 90.0f, 90.0f, 90.0f, 20u, 10u, 10u));
    ASSERT_TRUE(rhs.SetMid(0.0f, 0.0f, 0.0f));

    const GridParams a = get_grid_params(lhs);
    const GridParams b = get_grid_params(rhs);

    // Assert preconditions: dims match, spacings match (both 1.0 A on all axes),
    // origins match, both have unit cells, and cell a differs by ~10.0.
    ASSERT_EQ(a.x_dim, b.x_dim);
    ASSERT_EQ(a.y_dim, b.y_dim);
    ASSERT_EQ(a.z_dim, b.z_dim);
    ASSERT_DOUBLE_EQ(a.x_spacing, b.x_spacing);
    ASSERT_DOUBLE_EQ(a.y_spacing, b.y_spacing);
    ASSERT_DOUBLE_EQ(a.z_spacing, b.z_spacing);
    ASSERT_DOUBLE_EQ(a.x_origin, b.x_origin);
    ASSERT_DOUBLE_EQ(a.y_origin, b.y_origin);
    ASSERT_DOUBLE_EQ(a.z_origin, b.z_origin);
    ASSERT_TRUE(lhs.HasUnitCell());
    ASSERT_TRUE(rhs.HasUnitCell());
    ASSERT_NEAR(std::abs(get_unit_cell(lhs).a - get_unit_cell(rhs).a), 10.0, 0.1);

    EXPECT_FALSE(same_grid_geometry(lhs, rhs));
}

TEST(SameGridGeometry, FalseWhenOnlyNodeSpacingDiffers) {
    // Doubling only the x divisions halves the x node interval while leaving the
    // six cell parameters byte-identical. The compensating mid shift restores the
    // x origin. This proves the spacing comparison at src/Grid.cpp:186 is reachable.
    OESystem::OESkewGrid lhs;
    ASSERT_TRUE(lhs.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(lhs.SetUnitCell(10.0f, 10.0f, 10.0f, 90.0f, 90.0f, 90.0f, 10u, 10u, 10u));
    ASSERT_TRUE(lhs.SetMid(0.0f, 0.0f, 0.0f));

    OESystem::OESkewGrid rhs;
    ASSERT_TRUE(rhs.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(rhs.SetUnitCell(10.0f, 10.0f, 10.0f, 90.0f, 90.0f, 90.0f, 20u, 10u, 10u));
    ASSERT_TRUE(rhs.SetMid(-2.25f, 0.0f, 0.0f));

    const GridParams a = get_grid_params(lhs);
    const GridParams b = get_grid_params(rhs);

    // Preconditions: dims match, origins match, both have unit cells with matching
    // parameters, but x spacing differs by ~0.5 A.
    ASSERT_EQ(a.x_dim, b.x_dim);
    ASSERT_EQ(a.y_dim, b.y_dim);
    ASSERT_EQ(a.z_dim, b.z_dim);
    ASSERT_DOUBLE_EQ(a.x_origin, b.x_origin);
    ASSERT_DOUBLE_EQ(a.y_origin, b.y_origin);
    ASSERT_DOUBLE_EQ(a.z_origin, b.z_origin);
    ASSERT_TRUE(lhs.HasUnitCell());
    ASSERT_TRUE(rhs.HasUnitCell());
    const UnitCellParams ca = get_unit_cell(lhs);
    const UnitCellParams cb = get_unit_cell(rhs);
    ASSERT_DOUBLE_EQ(ca.a, cb.a);
    ASSERT_DOUBLE_EQ(ca.b, cb.b);
    ASSERT_DOUBLE_EQ(ca.c, cb.c);
    ASSERT_DOUBLE_EQ(ca.alpha, cb.alpha);
    ASSERT_DOUBLE_EQ(ca.beta, cb.beta);
    ASSERT_DOUBLE_EQ(ca.gamma, cb.gamma);
    ASSERT_NEAR(std::abs(a.x_spacing - b.x_spacing), 0.5, 0.01);

    EXPECT_FALSE(same_grid_geometry(lhs, rhs));
}

TEST(SameGridGeometry, FalseWhenOnlyUnitCellPresenceDiffers) {
    // Two grids with matching derived geometry (dims, spacings, origins all equal),
    // but one has a unit cell and the other does not. This proves the HasUnitCell
    // presence check at src/Grid.cpp:193 is reachable.
    //
    // lhs: dim-only construction, measured to have no unit cell and spacings
    // 0.5/0.5/0.5, x origin -0.75.
    OESystem::OESkewGrid lhs;
    ASSERT_TRUE(lhs.SetDim(4u, 5u, 6u));

    // rhs: matching derived geometry with a unit cell.
    OESystem::OESkewGrid rhs;
    ASSERT_TRUE(rhs.SetDim(4u, 5u, 6u));
    ASSERT_TRUE(rhs.SetUnitCell(2.0f, 2.5f, 3.0f, 90.0f, 90.0f, 90.0f, 4u, 5u, 6u));
    ASSERT_TRUE(rhs.SetMid(0.0f, 0.0f, 0.0f));

    const GridParams a = get_grid_params(lhs);
    const GridParams b = get_grid_params(rhs);

    // Preconditions: dims, spacings, origins all match, but HasUnitCell differs.
    ASSERT_EQ(a.x_dim, b.x_dim);
    ASSERT_EQ(a.y_dim, b.y_dim);
    ASSERT_EQ(a.z_dim, b.z_dim);
    ASSERT_DOUBLE_EQ(a.x_spacing, b.x_spacing);
    ASSERT_DOUBLE_EQ(a.y_spacing, b.y_spacing);
    ASSERT_DOUBLE_EQ(a.z_spacing, b.z_spacing);
    ASSERT_DOUBLE_EQ(a.x_origin, b.x_origin);
    ASSERT_DOUBLE_EQ(a.y_origin, b.y_origin);
    ASSERT_DOUBLE_EQ(a.z_origin, b.z_origin);
    ASSERT_FALSE(lhs.HasUnitCell());
    ASSERT_TRUE(rhs.HasUnitCell());

    EXPECT_FALSE(same_grid_geometry(lhs, rhs));
}

TEST(SameGridGeometry, FalseWhenOnlyDimensionDiffers) {
    // Two grids differing only in z_dim (6 vs 7), with a compensating mid shift
    // that keeps z origin equal. This proves the dim check at src/Grid.cpp:185
    // is reachable and isolated. FalseWhenADimensionDiffers (:1018) is not
    // mutation-proof because its grids also differ in z origin.
    OESystem::OESkewGrid lhs;
    ASSERT_TRUE(lhs.SetDim(4u, 5u, 6u));
    ASSERT_TRUE(lhs.SetUnitCell(4.0f, 5.0f, 6.0f, 90.0f, 90.0f, 90.0f, 4u, 5u, 6u));
    ASSERT_TRUE(lhs.SetMid(0.0f, 0.0f, 0.0f));

    OESystem::OESkewGrid rhs;
    ASSERT_TRUE(rhs.SetDim(4u, 5u, 7u));
    ASSERT_TRUE(rhs.SetUnitCell(4.0f, 5.0f, 6.0f, 90.0f, 90.0f, 90.0f, 4u, 5u, 6u));
    ASSERT_TRUE(rhs.SetMid(0.0f, 0.0f, 0.5f));

    const GridParams a = get_grid_params(lhs);
    const GridParams b = get_grid_params(rhs);

    // Preconditions: z_dim differs (6 vs 7), but x_dim and y_dim match; all three
    // spacings match; all three origins match; both have unit cells with matching
    // parameters.
    ASSERT_NE(a.z_dim, b.z_dim);
    ASSERT_EQ(a.x_dim, b.x_dim);
    ASSERT_EQ(a.y_dim, b.y_dim);
    ASSERT_DOUBLE_EQ(a.x_spacing, b.x_spacing);
    ASSERT_DOUBLE_EQ(a.y_spacing, b.y_spacing);
    ASSERT_DOUBLE_EQ(a.z_spacing, b.z_spacing);
    ASSERT_DOUBLE_EQ(a.x_origin, b.x_origin);
    ASSERT_DOUBLE_EQ(a.y_origin, b.y_origin);
    ASSERT_DOUBLE_EQ(a.z_origin, b.z_origin);
    ASSERT_TRUE(lhs.HasUnitCell());
    ASSERT_TRUE(rhs.HasUnitCell());
    const UnitCellParams ca = get_unit_cell(lhs);
    const UnitCellParams cb = get_unit_cell(rhs);
    ASSERT_DOUBLE_EQ(ca.a, cb.a);
    ASSERT_DOUBLE_EQ(ca.b, cb.b);
    ASSERT_DOUBLE_EQ(ca.c, cb.c);
    ASSERT_DOUBLE_EQ(ca.alpha, cb.alpha);
    ASSERT_DOUBLE_EQ(ca.beta, cb.beta);
    ASSERT_DOUBLE_EQ(ca.gamma, cb.gamma);

    EXPECT_FALSE(same_grid_geometry(lhs, rhs));
}

TEST(GridParamsDerivation, DerivesTheExpectedValuesForAKnownGrid) {
    // MakeSkewGrid(4,5,6) sets cell edges equal to the dims with matching divisions,
    // so each axis's node interval is edge/divisions == 1.0 A by construction.
    // This is the independent assertion proving the derivation is correct.
    const OESystem::OESkewGrid grid = MakeSkewGrid(4u, 5u, 6u);
    const GridParams gp = get_grid_params(grid);

    // Dims match the construction.
    EXPECT_EQ(gp.x_dim, 4u);
    EXPECT_EQ(gp.y_dim, 5u);
    EXPECT_EQ(gp.z_dim, 6u);

    // Spacings are 1.0 A on all axes (independent: derived from the fixture, not
    // from reading the implementation).
    EXPECT_NEAR(gp.x_spacing, 1.0, 1e-6);
    EXPECT_NEAR(gp.y_spacing, 1.0, 1e-6);
    EXPECT_NEAR(gp.z_spacing, 1.0, 1e-6);

    // The derivation's arithmetic is self-consistent: the far coordinate on each
    // axis equals origin + (dim - 1) * spacing.
    const std::array<unsigned int, 3> n = {gp.x_dim, gp.y_dim, gp.z_dim};
    const std::array<unsigned int, 3> step = {1u, n[0], n[0] * n[1]}; // x-fastest linearization
    const std::array<double, 3> origin = {gp.x_origin, gp.y_origin, gp.z_origin};
    const std::array<double, 3> spacing = {gp.x_spacing, gp.y_spacing, gp.z_spacing};

    for (int axis = 0; axis < 3; ++axis) {
        std::array<float, 3> coord = {0.0f, 0.0f, 0.0f};
        ASSERT_TRUE(
            grid.ElementToSpatialCoord((n[axis] - 1u) * step[axis], coord[0], coord[1], coord[2]));
        const double expected_far = origin[axis] + (n[axis] - 1u) * spacing[axis];
        EXPECT_NEAR(static_cast<double>(coord[axis]), expected_far, 1e-5);
    }

    // Origins equal what ElementToSpatialCoord(0) reports. This shares its oracle
    // with the implementation (both read element 0), so it is a consistency check
    // rather than an independent one — the spacings and span identity above are
    // the load-bearing assertions.
    float x0 = 0.0f, y0 = 0.0f, z0 = 0.0f;
    ASSERT_TRUE(grid.ElementToSpatialCoord(0u, x0, y0, z0));
    EXPECT_DOUBLE_EQ(gp.x_origin, static_cast<double>(x0));
    EXPECT_DOUBLE_EQ(gp.y_origin, static_cast<double>(y0));
    EXPECT_DOUBLE_EQ(gp.z_origin, static_cast<double>(z0));

    // Limitation: this fixture is isotropic 1.0 A on all three axes, so it cannot
    // catch an x/y/z divisor swap. Task 6's test_per_axis_spacing_matches_gemmi
    // owns that case against real anisotropic assets.
}

TEST(GridContainsDegenerateParams, AZeroNodeAxisNearTheOriginAdmitsNothing) {
    // GridParams is a public struct with public fields, so get_grid_params's
    // "at least two nodes on every axis" check does not stand between a caller
    // and grid_contains. A zero-node axis used to make the predicate answer yes
    // almost everywhere: dim - 1 was unsigned, so 0u - 1u wrapped to 2^32 - 1,
    // putting the axis's far endpoint there and widening the span tolerance to
    // some 1536 A. The accepted range measured [-1536 A, 4.29e9 A].
    GridParams gp;
    gp.x_origin = gp.y_origin = gp.z_origin = 0.0;
    gp.x_dim = gp.y_dim = gp.z_dim = 2u;
    gp.x_spacing = gp.y_spacing = gp.z_spacing = 1.0;

    // The premise: this baseline discriminates. Without it a failure below could
    // be a grid that admits everything for some unrelated reason.
    ASSERT_TRUE(grid_contains(gp, 0.5, 0.5, 0.5));
    ASSERT_FALSE(grid_contains(gp, 5.0, 0.5, 0.5));

    gp.x_dim = 0u;

    // At this origin a zero-node axis spans nothing, so nothing lies within it
    // -- not even the coordinate its first node would have occupied.
    EXPECT_FALSE(grid_contains(gp, 0.0, 0.5, 0.5));
    EXPECT_FALSE(grid_contains(gp, 0.5, 0.5, 0.5));

    // The two points that bracketed each end of the old accepted range. Both
    // sat inside it, so either one alone would have caught the wraparound.
    EXPECT_FALSE(grid_contains(gp, -1000.0, 0.5, 0.5));
    EXPECT_FALSE(grid_contains(gp, 1.0e9, 0.5, 0.5));

    // Scoped to an origin at zero on purpose. The span tolerance grows with
    // distance from the Cartesian origin and is deliberately uncapped, so far
    // enough out a zero-node axis admits a band again: at an origin of 1e8 A
    // with a 1 A interval the admitted offsets measured [-35, 34] A. That is
    // the uncapped boundary tolerance every axis carries, not a remnant of the
    // wraparound pinned here, so this test does not reach for it.
}
