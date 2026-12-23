#include <gtest/gtest.h>

#include "vallis/chem/detail/sequence/matrices.h"

#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace vallis::chem::detail::sequence;

TEST(Matrices, EveryCellEqualsTheNcbiFile) {
    const std::vector<std::pair<Matrix, std::string>> matrices = {{Matrix::BLOSUM62, "BLOSUM62"},
                                                                  {Matrix::BLOSUM80, "BLOSUM80"},
                                                                  {Matrix::PAM30, "PAM30"},
                                                                  {Matrix::PAM70, "PAM70"}};
    for (const auto& [matrix, name] : matrices) {
        std::ifstream in(std::string(VALLIS_SEQUENCE_TEST_DATA_DIR) + "/sequence/ncbi/" + name);
        ASSERT_TRUE(in) << name;
        std::string columns;
        std::size_t rows = 0;
        for (std::string line; std::getline(in, line);) {
            if (line.empty() || line[0] == '#') {
                continue;
            }
            std::istringstream fields(line);
            if (columns.empty()) {
                for (char letter = '\0'; fields >> letter;) {
                    columns += letter;
                }
                ASSERT_EQ(columns.size(), 24u) << name;
                continue;
            }
            char row = '\0';
            ASSERT_TRUE(fields >> row) << name;
            for (const char column : columns) {
                int value = 0;
                ASSERT_TRUE(fields >> value) << name << ' ' << row << column;
                EXPECT_EQ(matrix_score(matrix, row, column), value) << name << ' ' << row << column;
            }
            ++rows;
        }
        EXPECT_EQ(rows, 24u) << name;
    }
}

TEST(Matrices, MatrixIsSymmetric) {
    const std::string symbols = "ARNDCQEGHILKMFPSTWYVBZX*";
    for (const char a : symbols) {
        for (const char b : symbols) {
            EXPECT_EQ(matrix_score(Matrix::BLOSUM62, a, b), matrix_score(Matrix::BLOSUM62, b, a))
                << a << b;
        }
    }
}

TEST(Matrices, LowercaseAndUnknownLetters) {
    EXPECT_EQ(matrix_score(Matrix::BLOSUM62, 'J', 'X'), matrix_score(Matrix::BLOSUM62, 'X', 'X'));
    EXPECT_EQ(matrix_score(Matrix::BLOSUM62, 'W', 'W'), 11);
    EXPECT_EQ(matrix_score(Matrix::BLOSUM62, 'w', 'w'), matrix_score(Matrix::BLOSUM62, 'W', 'W'));
    EXPECT_EQ(matrix_score(Matrix::BLOSUM62, 'J', 'A'), matrix_score(Matrix::BLOSUM62, 'X', 'A'));
}

TEST(Matrices, MatchMismatchHasNoTable) {
    EXPECT_THROW(matrix_score(Matrix::MATCH_MISMATCH, 'A', 'A'), std::invalid_argument);
}

TEST(Matrices, AValueOutsideTheEnumerationHasNoTable) {
    EXPECT_THROW(matrix_score(static_cast<Matrix>(99), 'A', 'A'), std::invalid_argument);
}
