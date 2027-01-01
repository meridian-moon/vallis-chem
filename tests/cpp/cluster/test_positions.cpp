/**
 * @file test_positions.cpp
 * @brief Results over the kept items, rewritten to the caller's positions.
 */

#include <gtest/gtest.h>

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "cluster/positions.h"
#include "vallis/chem/cluster/types.h"

using vallis::chem::cluster::Clusters;
using vallis::chem::cluster::Label;
using vallis::chem::cluster::NOISE_LABEL;
using vallis::chem::cluster::detail::map_to_positions;

TEST(PositionsTest, MapsKeptItemsToTheCallersPositions) {
    std::vector<Label> labels{0, 1, 0};
    Clusters members{{0, 2}, {1}};
    map_to_positions(labels, members, {0, 2, 3}, 5);
    EXPECT_EQ(labels, (std::vector<Label>{0, NOISE_LABEL, 1, 0, NOISE_LABEL}));
    EXPECT_EQ(members, (Clusters{{0, 3}, {2}}));
}

TEST(PositionsTest, IdentityPositionsChangeNothing) {
    std::vector<Label> labels{0, 1, NOISE_LABEL, 0};
    Clusters members{{0, 3}, {1}};
    map_to_positions(labels, members, {0, 1, 2, 3}, 4);
    EXPECT_EQ(labels, (std::vector<Label>{0, 1, NOISE_LABEL, 0}));
    EXPECT_EQ(members, (Clusters{{0, 3}, {1}}));
}

TEST(PositionsTest, NoKeptItemsGiveAllNoise) {
    std::vector<Label> labels;
    Clusters members;
    map_to_positions(labels, members, {}, 3);
    EXPECT_EQ(labels, (std::vector<Label>(3, NOISE_LABEL)));
    EXPECT_TRUE(members.empty());
}

TEST(PositionsTest, RefusesAPositionCountUnlikeTheLabelCount) {
    std::vector<Label> labels{0, 1, 0};
    Clusters members{{0, 2}, {1}};
    EXPECT_THROW(map_to_positions(labels, members, {0, 2}, 5), std::invalid_argument);
    EXPECT_EQ(labels, (std::vector<Label>{0, 1, 0}));
    EXPECT_EQ(members, (Clusters{{0, 2}, {1}}));
}

TEST(PositionsTest, RefusesAPositionNotBelowTheCount) {
    std::vector<Label> labels{0, 1, 0};
    Clusters members{{0, 2}, {1}};
    EXPECT_THROW(map_to_positions(labels, members, {0, 2, 5}, 5), std::invalid_argument);
    EXPECT_EQ(labels, (std::vector<Label>{0, 1, 0}));
    EXPECT_EQ(members, (Clusters{{0, 2}, {1}}));
}

TEST(PositionsTest, RefusesPositionsThatAreNotStrictlyAscending) {
    std::vector<Label> labels{0, 1, 0};
    Clusters members{{0, 2}, {1}};
    EXPECT_THROW(map_to_positions(labels, members, {0, 3, 2}, 5), std::invalid_argument);
    EXPECT_THROW(map_to_positions(labels, members, {0, 2, 2}, 5), std::invalid_argument);
    EXPECT_EQ(labels, (std::vector<Label>{0, 1, 0}));
    EXPECT_EQ(members, (Clusters{{0, 2}, {1}}));
}

TEST(PositionsTest, RefusesAMemberThatIsNotAKeptItem) {
    std::vector<Label> labels{0, 1, 0};
    Clusters members{{0, 3}, {1}};
    EXPECT_THROW(map_to_positions(labels, members, {0, 2, 3}, 5), std::invalid_argument);
    EXPECT_EQ(labels, (std::vector<Label>{0, 1, 0}));
    EXPECT_EQ(members, (Clusters{{0, 3}, {1}}));
}
