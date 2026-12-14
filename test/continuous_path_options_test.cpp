#include "../examples/continuous_path_geometry.h"
#include "../examples/continuous_path_options.h"

#include <cstdlib>
#include <expected>
#include <initializer_list>
#include <limits>
#include <print>
#include <string_view>
#include <vector>

namespace {
    void require(const bool condition, const std::string_view message) {
        if (!condition) {
            std::println(stderr, "test failure: {}", message);
            std::exit(1);
        }
    }

    std::expected<path_tempo::example::ContinuousPathOptions, std::string> parse(const std::initializer_list<std::string_view> arguments) {
        return path_tempo::example::parseContinuousPathOptions(std::vector<std::string_view> {arguments});
    }

    void testRequiredOptionsAndDefaultVelocityScale() {
        const auto parsed = parse({"reference.txt", "-j", "12.5", "-m", "zero", "-u", "inch", "-a", "4.25"});

        require(parsed.has_value(), "required options should parse in any order");
        require(parsed->mode == path_tempo::example::ContinuousPathMode::Zero, "zero should select zero boundary acceleration");
        require(parsed->unit == path_tempo::example::Unit::Inch, "inch should select inch units");
        require(parsed->maximumAcceleration == 4.25, "-a should set the acceleration limit");
        require(parsed->maximumJerk == 12.5, "-j should set the jerk limit");
        require(parsed->velocityScale == 1.0, "the PathPiece velocity scale should default to one");
        require(parsed->geometryPath == "reference.txt", "the positional argument should set the geometry path");
    }

    void testExplicitVelocityScaleAndMillimeters() {
        const auto parsed = parse({"-u", "mm", "-m", "optimized", "-a", "250", "-v", "1.75", "geometry.txt", "-j", "1000"});

        require(parsed.has_value(), "the optional velocity scale should parse");
        require(parsed->mode == path_tempo::example::ContinuousPathMode::Optimized, "optimized should select optimized boundary acceleration");
        require(parsed->unit == path_tempo::example::Unit::Millimeter, "mm should select millimeter units");
        require(parsed->velocityScale == 1.75, "-v should set the PathPiece velocity scale");
    }

    void testRequiredArguments() {
        require(!parse({"-u", "inch", "-a", "1", "-j", "2", "geometry.txt"}), "-m should be required");
        require(!parse({"-m", "zero", "-a", "1", "-j", "2", "geometry.txt"}), "-u should be required");
        require(!parse({"-m", "zero", "-u", "inch", "-j", "2", "geometry.txt"}), "-a should be required");
        require(!parse({"-m", "zero", "-u", "inch", "-a", "1", "geometry.txt"}), "-j should be required");
        require(!parse({"-m", "zero", "-u", "inch", "-a", "1", "-j", "2"}), "the geometry path should be required");
    }

    void testInvalidArguments() {
        require(!parse({"-m", "fast", "-u", "inch", "-a", "1", "-j", "2", "geometry.txt"}), "unknown modes should fail");
        require(!parse({"-m", "zero", "-u", "meter", "-a", "1", "-j", "2", "geometry.txt"}), "unknown units should fail");
        require(!parse({"-m", "zero", "-u", "inch", "-a", "0", "-j", "2", "geometry.txt"}), "zero acceleration should fail");
        require(!parse({"-m", "zero", "-u", "inch", "-a", "1", "-j", "nan", "geometry.txt"}), "non-finite jerk should fail");
        require(!parse({"-m", "zero", "-u", "inch", "-a", "1", "-j", "2", "-v", "-1", "geometry.txt"}), "negative velocity scale should fail");
        require(!parse({"-m", "zero", "-u", "inch", "-a", "1", "-a", "2", "-j", "3", "geometry.txt"}), "duplicate options should fail");
        require(!parse({"-m", "zero", "-u", "inch", "-a", "1", "-j", "2", "first.txt", "second.txt"}), "multiple geometry files should fail");
        require(!parse({"-m", "zero", "-u", "inch", "-a", "1", "-j", "2", "-x", "geometry.txt"}), "unknown options should fail");
    }

    void testSpatialOption() {
        const auto parsed = parse({"-m", "spatial", "-u", "inch", "-a", "10", "-j", "500", "geometry.txt"});
        require(parsed && parsed->mode == path_tempo::example::ContinuousPathMode::Spatial, "spatial should select spatial planning");
        require(modeArgument(parsed->mode) == "spatial", "spatial argument should round trip");

        const auto polygon = parse({"-m", "polygon", "-u", "inch", "-a", "10", "-j", "500", "geometry.txt"});
        require(polygon && modeArgument(polygon->mode) == "polygon", "polygon argument should round trip");
    }

    void testVelocityLimitScaling() {
        const auto scaled = path_tempo::example::scaleVelocityLimit(12.0, 0.5);

        require(scaled.has_value() && *scaled == 6.0, "finite velocity scaling should succeed");
        require(!path_tempo::example::scaleVelocityLimit(std::numeric_limits<double>::max(), 2.0), "overflowing velocity scaling should fail");
    }

    void testCurveIntervalCanonicalization() {
        constexpr double length = 1.0;
        const auto lineEnd = path_tempo::example::canonicalCurveIntervalEnd(0.0, length + 5e-11, length, "line");
        const auto arcEnd = path_tempo::example::canonicalCurveIntervalEnd(0.25, length + 5e-11, length, "arc");

        require(lineEnd.has_value() && *lineEnd == length, "a tolerated line endpoint excess should be canonicalized to the geometry length");
        require(arcEnd.has_value() && *arcEnd == length, "a tolerated arc endpoint excess should be canonicalized to the geometry length");
        require(!path_tempo::example::canonicalCurveIntervalEnd(0.0, length + 2e-10, length, "line"), "a material interval excess should be rejected");
        require(!path_tempo::example::canonicalCurveIntervalEnd(length, length + 5e-11, length, "arc"), "an interval beginning at the geometry end should be rejected");
    }
}

int main() {
    testRequiredOptionsAndDefaultVelocityScale();
    testExplicitVelocityScaleAndMillimeters();
    testRequiredArguments();
    testInvalidArguments();
    testSpatialOption();
    testVelocityLimitScaling();
    testCurveIntervalCanonicalization();

    return 0;
}
