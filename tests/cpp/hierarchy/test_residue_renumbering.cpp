#include "vallis/chem/hierarchy.h"

#include <gtest/gtest.h>

#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::hierarchy::test {

namespace {

ResidueKey make_key(const std::string& chain, int number, char insertion_code = ' ',
                    const std::string& name = "") {
    ResidueKey key;
    key.chain = chain;
    key.number = number;
    key.insertion_code = insertion_code;
    key.name = name;
    return key;
}

/// A residue of chain A without insertion codes.
RenumberedResidue moved(int from, int to, const std::string& name = "GLY") {
    return {make_key("A", from, ' ', name), make_key("A", to, ' ', name)};
}

RenumberedResidue water(int from, int to) {
    RenumberedResidue residue = moved(from, to, "HOH");
    residue.polymer = false;
    return residue;
}

/// Check every field, because key equality ignores the name.
void expect_key(const std::optional<ResidueKey>& key, const std::string& chain, int number,
                char insertion_code = ' ', const std::string& name = "",
                const std::string& component = "") {
    ASSERT_TRUE(key.has_value());
    EXPECT_EQ(key->chain, chain);
    EXPECT_EQ(key->number, number);
    EXPECT_EQ(key->insertion_code, insertion_code);
    EXPECT_EQ(key->name, name);
    EXPECT_EQ(key->component, component);
}

} // namespace

TEST(ResidueRenumbering, FindsResiduesOfTheMolecule) {
    const ResidueRenumbering renumbering(
        {moved(10, 110), moved(11, 111), moved(14, 114), moved(15, 115), water(401, 401)});
    ResidueKey asked = make_key("A", 10, ' ', "ALA");
    asked.component = "protein";
    expect_key(renumbering.Find(asked), "A", 110, ' ', "ALA", "protein");
    expect_key(renumbering.Place(asked), "A", 110, ' ', "ALA", "protein");
    expect_key(renumbering.Find(make_key("A", 401)), "A", 401);
    EXPECT_FALSE(renumbering.Find(make_key("A", 12)).has_value());
    EXPECT_FALSE(renumbering.Find(make_key("B", 10)).has_value());
}

TEST(ResidueRenumbering, FindNormalizesInsertionCodes) {
    const ResidueRenumbering renumbering(
        {{make_key("A", 52, 'a', "GLY"), make_key("A", 53, ' ', "GLY")}});
    expect_key(renumbering.Find(make_key("A", 52, 'A')), "A", 53);
    EXPECT_FALSE(renumbering.Find(make_key("A", 52)).has_value());
}

TEST(ResidueRenumbering, NameTellsResiduesOfOnePositionApart) {
    const ResidueRenumbering apart({moved(22, 5, "PRO"), moved(22, 6, "SER")});
    expect_key(apart.Find(make_key("A", 22, ' ', "PRO")), "A", 5, ' ', "PRO");
    expect_key(apart.Find(make_key("A", 22, ' ', "SER")), "A", 6, ' ', "SER");
    EXPECT_FALSE(apart.Find(make_key("A", 22)).has_value());
    EXPECT_FALSE(apart.Find(make_key("A", 22, ' ', "THR")).has_value());

    const ResidueRenumbering together({moved(22, 5, "PRO"), moved(22, 5, "SER")});
    expect_key(together.Find(make_key("A", 22)), "A", 5);
    EXPECT_FALSE(together.Find(make_key("A", 22, ' ', "THR")).has_value());
}

TEST(ResidueRenumbering, NoPlaceForAnUnresolvedNameAtAPositionOfTheMolecule) {
    // The neighbors agree on +100, but residue 22 is not absent.
    const ResidueRenumbering renumbering(
        {moved(21, 121), moved(22, 122, "PRO"), moved(22, 130, "SER"), moved(23, 123)});
    EXPECT_FALSE(renumbering.Place(make_key("A", 22)).has_value());
    EXPECT_FALSE(renumbering.Place(make_key("A", 22, ' ', "THR")).has_value());
}

TEST(ResidueRenumbering, PlacesAnAbsentResidueWithEqualShifts) {
    const ResidueRenumbering renumbering(
        {moved(10, 110), moved(11, 111), moved(14, 114), moved(15, 115), water(401, 401)});
    ResidueKey asked = make_key("A", 12, ' ', "LYS");
    asked.component = "protein";
    expect_key(renumbering.Place(asked), "A", 112, ' ', "LYS", "protein");
    expect_key(renumbering.Place(make_key("A", 12, 'B')), "A", 112, 'B');
    expect_key(renumbering.Place(make_key("A", 11, 'A')), "A", 111, 'A');
}

TEST(ResidueRenumbering, NoPlaceWhenShiftsDiffer) {
    const ResidueRenumbering renumbering(
        {moved(10, 110), moved(11, 111), moved(14, 112), moved(15, 113)});
    EXPECT_FALSE(renumbering.Place(make_key("A", 12)).has_value());
}

TEST(ResidueRenumbering, NoPlaceNextToResiduesOfOnePositionWithDifferentShifts) {
    const ResidueRenumbering renumbering({moved(22, 5, "PRO"), moved(22, 6, "SER")});
    EXPECT_FALSE(renumbering.Place(make_key("A", 23)).has_value());
}

TEST(ResidueRenumbering, PlacesBeyondAnEndWithTheOneNeighbour) {
    const ResidueRenumbering renumbering(
        {moved(10, 110), moved(11, 111), moved(14, 114), moved(15, 115), water(401, 401)});
    expect_key(renumbering.Place(make_key("A", 16)), "A", 116);
    expect_key(renumbering.Place(make_key("A", 9)), "A", 109);
}

TEST(ResidueRenumbering, NoPlaceWithoutAPolymerNeighbour) {
    const ResidueRenumbering renumbering({water(401, 501), {make_key("B", 1), make_key("B", 2)}});
    EXPECT_FALSE(renumbering.Place(make_key("A", 402)).has_value());
}

TEST(ResidueRenumbering, NoPlaceOnATakenPosition) {
    const ResidueRenumbering by_water({moved(14, 114), moved(15, 115), water(401, 116)});
    EXPECT_FALSE(by_water.Place(make_key("A", 16)).has_value());
    expect_key(by_water.Place(make_key("A", 17)), "A", 117);

    // Insertion codes compare normalized.
    const ResidueRenumbering by_code(
        {moved(15, 115), {make_key("A", 401, ' ', "HOH"), make_key("A", 115, 'a', "HOH"), false}});
    EXPECT_FALSE(by_code.Place(make_key("A", 15, 'A')).has_value());

    // The same number in another chain is free.
    const ResidueRenumbering other_chain({moved(15, 115), {make_key("B", 1), make_key("B", 116)}});
    expect_key(other_chain.Place(make_key("A", 16)), "A", 116);
}

TEST(ResidueRenumbering, NoPlaceNextToAChangedInsertionCode) {
    const ResidueRenumbering renumbering(
        {{make_key("A", 11, ' ', "GLY"), make_key("A", 11, 'A', "GLY")}, moved(14, 14)});
    EXPECT_FALSE(renumbering.Place(make_key("A", 12)).has_value());
    EXPECT_FALSE(renumbering.Place(make_key("A", 10)).has_value());
    expect_key(renumbering.Place(make_key("A", 15)), "A", 15);
}

TEST(ResidueRenumbering, OrdersNeighboursByOldNumberNotByEntry) {
    // 20 and 30 are the neighbors of 25 although 10 comes between them in the vector.
    const ResidueRenumbering renumbering({moved(30, 130), moved(10, 15), moved(20, 120)});
    expect_key(renumbering.Place(make_key("A", 25)), "A", 125);
    EXPECT_FALSE(renumbering.Place(make_key("A", 12)).has_value());
}

TEST(ResidueRenumbering, NoPlaceOutsideTheRangeOfInt) {
    constexpr int MAX = std::numeric_limits<int>::max();
    constexpr int MIN = std::numeric_limits<int>::min();
    const ResidueRenumbering up({moved(1, 101)});
    EXPECT_FALSE(up.Place(make_key("A", MAX)).has_value());
    expect_key(up.Place(make_key("A", MAX - 100)), "A", MAX);
    const ResidueRenumbering down({moved(101, 1)});
    EXPECT_FALSE(down.Place(make_key("A", MIN)).has_value());
    // The shift itself does not fit in int.
    const ResidueRenumbering across({moved(MIN, MAX)});
    expect_key(across.Place(make_key("A", MIN, 'A')), "A", MAX, 'A');
    EXPECT_FALSE(across.Place(make_key("A", 0)).has_value());
}

TEST(ResidueRenumbering, UnchangedChainKeepsEveryKey) {
    const ResidueRenumbering renumbering(
        {moved(10, 110),
         {make_key("B", 1, ' ', "PRO"), make_key("B", 1, ' ', "PRO")},
         {make_key("B", 1, ' ', "SER"), make_key("B", 1, ' ', "SER")}});
    ResidueKey absent = make_key("B", 999, 'b', "ALA");
    absent.component = "protein";
    expect_key(renumbering.Place(absent), "B", 999, 'b', "ALA", "protein");
    expect_key(renumbering.Place(make_key("B", 1, ' ', "THR")), "B", 1, ' ', "THR");
    expect_key(renumbering.Place(make_key("C", 7)), "C", 7);
    EXPECT_FALSE(renumbering.Find(make_key("C", 7)).has_value());
}

TEST(ResidueRenumbering, TellsWhetherAnythingChanges) {
    EXPECT_FALSE(ResidueRenumbering().ChangesAnything());
    EXPECT_TRUE(ResidueRenumbering().Residues().empty());
    expect_key(ResidueRenumbering().Place(make_key("A", 3)), "A", 3);

    const ResidueRenumbering same(
        {moved(10, 10), {make_key("A", 11, 'a'), make_key("A", 11, 'A')}});
    EXPECT_FALSE(same.ChangesAnything());
    ASSERT_EQ(same.Residues().size(), 2U);
    EXPECT_EQ(same.Residues()[1].from.insertion_code, 'a');

    EXPECT_TRUE(ResidueRenumbering({moved(10, 10), water(401, 402)}).ChangesAnything());
    EXPECT_TRUE(
        ResidueRenumbering({{make_key("A", 11), make_key("A", 11, 'A')}}).ChangesAnything());
}

TEST(ResidueRenumbering, RefusesBadPairs) {
    const auto build = [](const std::vector<RenumberedResidue>& residues) {
        return ResidueRenumbering(residues);
    };
    EXPECT_THROW(build({{make_key("A", 1), make_key("B", 1)}}), std::invalid_argument);
    EXPECT_THROW(build({{make_key("A", 1, ' ', "GLY"), make_key("A", 1, ' ', "ALA")}}),
                 std::invalid_argument);

    ResidueKey with_component = make_key("A", 1);
    with_component.component = "protein";
    EXPECT_THROW(build({{with_component, make_key("A", 1)}}), std::invalid_argument);
    EXPECT_THROW(build({{make_key("A", 1), with_component}}), std::invalid_argument);

    EXPECT_THROW(build({moved(1, 2), moved(3, 4), moved(1, 5)}), std::invalid_argument);
    EXPECT_THROW(build({{make_key("A", 1, 'a'), make_key("A", 2)},
                        {make_key("A", 1, 'A'), make_key("A", 3)}}),
                 std::invalid_argument);
}

} // namespace vallis::chem::hierarchy::test
