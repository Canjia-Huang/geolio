#pragma once
#include <geolio/directional/spherical_harmonics.h>
#include <gtest/gtest.h>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

namespace geolio::test
{
    /// Compare ordered SH blocks with independent fixtures. See tests/data/sh_reference/README.md.
    /// Bound both the worst local error and the RMS of per-element Euclidean distances.
    inline void check_sh_reference(const char* filename, const std::vector<double>& actual,
                                   double max_error, double rms_error) {
        SCOPED_TRACE(filename);
        std::ifstream input(std::string(TEST_DATA_PATH) + "sh_reference/" + filename);
        ASSERT_TRUE(input);
        ASSERT_FALSE(actual.empty());
        ASSERT_EQ(actual.size() % 9, 0u);
        double squared_error = 0.;
        for (std::size_t offset = 0; offset < actual.size(); offset += 9) {
            sh4::Coefficients expected;
            for (int j = 0; j < 9; ++j)
                ASSERT_TRUE(input >> expected[j]) << "Coefficient " << offset + j;
            const Eigen::Map<const sh4::Coefficients> computed(actual.data() + offset);
            const double error = (computed - expected).norm();
            EXPECT_LE(error, max_error) << "Element " << offset / 9;
            squared_error += error * error;
        }
        EXPECT_TRUE((input >> std::ws).eof()) << "Unexpected extra coefficients";
        EXPECT_LE(std::sqrt(squared_error / (actual.size() / 9)), rms_error);
    }
}
