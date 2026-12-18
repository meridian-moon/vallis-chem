#include <gtest/gtest.h>

#include "data/allen_1987.h"

#include <cstring>
#include <set>
#include <string>

namespace vallis::chem::health::test {

TEST(AllenTable, RowsHaveValidFields) {
    std::set<int> seen;
    for (const data::AllenRow& row : data::allen_rows()) {
        SCOPED_TRACE("Allen row " + std::to_string(row.row));
        EXPECT_GE(row.row, 1);
        EXPECT_LE(row.row, 742);
        EXPECT_TRUE(seen.insert(row.row).second) << "row appears twice";
        EXPECT_GT(std::strlen(row.bond), 0U);
        EXPECT_NE(std::strstr(row.smarts, ":1]"), nullptr);
        EXPECT_NE(std::strstr(row.smarts, ":2]"), nullptr);
        // The paper's values run from 1.124 A (N(2)-N(1)) to 2.926 A (I-Te(4)).
        EXPECT_GE(row.d, 1.0);
        EXPECT_LE(row.d, 3.0);
        // A slop of 0 is allowed because every row has sigma of at least 0.003 A.
        EXPECT_GE(row.sigma, 0.003);
        EXPECT_GE(row.n, 1);
    }
}

} // namespace vallis::chem::health::test
