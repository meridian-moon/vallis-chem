#include "vallis/chem/detail/sequence/fasta.h"

#include "vallis/chem/detail/sequence/residue_codes.h"

#include <cstddef>
#include <stdexcept>

namespace vallis::chem::detail::sequence {

namespace {

[[noreturn]] void throw_at(const char* problem, std::size_t offset) {
    throw std::invalid_argument(std::string("extended FASTA: ") + problem + " at offset " +
                                std::to_string(offset));
}

/// Reject a token that extended FASTA cannot hold.
void check_token(const std::string& token) {
    if (token.empty()) {
        throw std::invalid_argument("extended FASTA: empty token");
    }
    if (token.find_first_of("[]") != std::string::npos) {
        throw std::invalid_argument("extended FASTA: bracket in token '" + token + "'");
    }
}

} // namespace

std::vector<std::string> tokenize_extended_fasta(std::string_view text) {
    std::vector<std::string> tokens;
    for (std::size_t i = 0; i < text.size(); ++i) {
        if (text[i] == ']') {
            throw_at("']' with no '['", i);
        }
        if (text[i] != '[') {
            tokens.emplace_back(1, text[i]);
            continue;
        }
        const std::size_t close = text.find_first_of("[]", i + 1);
        if (close == std::string_view::npos) {
            throw_at("unclosed '['", i);
        }
        if (text[close] == '[') {
            throw_at("'[' inside a bracketed name", close);
        }
        if (close == i + 1) {
            throw_at("empty '[]'", i);
        }
        tokens.emplace_back(text.substr(i + 1, close - i - 1));
        i = close;
    }
    return tokens;
}

std::string format_extended_fasta(const std::vector<std::string>& tokens) {
    std::string text;
    for (const std::string& token : tokens) {
        check_token(token);
        if (token.size() == 1) {
            text += token;
        } else {
            text += '[' + token + ']';
        }
    }
    return text;
}

char token_letter(const std::string& token) {
    check_token(token);
    if (token.size() > 1) {
        return one_letter_code(token, {});
    }
    const char letter = token.front();
    return (letter >= 'a' && letter <= 'z') ? static_cast<char>(letter - 'a' + 'A') : letter;
}

} // namespace vallis::chem::detail::sequence
