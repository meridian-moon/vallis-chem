#include <gtest/gtest.h>

#include "vallis/chem/detail/sequence/fasta.h"

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace vallis::chem::detail::sequence;

using Tokens = std::vector<std::string>;

TEST(Fasta, TokenizeAndFormatRoundTrip) {
    EXPECT_EQ(tokenize_extended_fasta("AC[MSE]D"), (Tokens{"A", "C", "MSE", "D"}));
    EXPECT_EQ(format_extended_fasta({"A", "C", "MSE", "D"}), "AC[MSE]D");
}

TEST(Fasta, EveryOtherCharacterIsOneTokenUnchanged) {
    EXPECT_EQ(tokenize_extended_fasta("a -\n*"), (Tokens{"a", " ", "-", "\n", "*"}));
    EXPECT_EQ(format_extended_fasta({"a", " ", "-", "\n", "*"}), "a -\n*");
}

TEST(Fasta, EmptyTextAndOneLetterName) {
    EXPECT_EQ(tokenize_extended_fasta(""), Tokens{});
    EXPECT_EQ(format_extended_fasta({}), "");
    EXPECT_EQ(tokenize_extended_fasta("[A]"), Tokens{"A"});
    EXPECT_EQ(format_extended_fasta({"A"}), "A");
}

TEST(Fasta, MalformedTextThrowsWithOffset) {
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"AC[MSE", "offset 2"},  // unclosed
        {"A[]C", "offset 1"},    // empty
        {"A[M[SE]", "offset 3"}, // '[' inside a name
        {"AC]", "offset 2"},     // ']' with no '['
        {"[MSE]]", "offset 5"},
    };
    for (const auto& [text, offset] : cases) {
        try {
            tokenize_extended_fasta(text);
            ADD_FAILURE() << text << " did not throw";
        } catch (const std::invalid_argument& error) {
            EXPECT_NE(std::string(error.what()).find(offset), std::string::npos)
                << text << ": " << error.what();
        }
    }
}

TEST(Fasta, TokenLetter) {
    EXPECT_EQ(token_letter("a"), 'A');
    EXPECT_EQ(token_letter("A"), 'A');
    EXPECT_EQ(token_letter("-"), '-');
    EXPECT_EQ(token_letter("MSE"), 'M');
    EXPECT_EQ(token_letter("HIE"), 'H');
    EXPECT_EQ(token_letter("ZZZ"), 'X');
}

TEST(Fasta, TokensThatCannotBeReadBackThrow) {
    for (const auto* token : {"", "[", "]", "[MSE]", "M[E", "M]E"}) {
        EXPECT_THROW(token_letter(token), std::invalid_argument) << token;
        EXPECT_THROW(format_extended_fasta({"A", token}), std::invalid_argument) << token;
    }
}
