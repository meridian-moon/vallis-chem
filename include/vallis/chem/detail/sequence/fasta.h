/// \file fasta.h
/// \brief Extended FASTA: one-letter sequences with `[NAME]` tokens for other residues.
#pragma once

#include <string>
#include <string_view>
#include <vector>

namespace vallis::chem::detail::sequence {

/// \brief Split an extended-FASTA sequence into tokens.
///
/// `[NAME]` is one token, returned without its brackets. Every other character is one token,
/// returned unchanged: whitespace, line breaks and lower case included, and no FASTA header
/// line is recognised. A character is one byte, so non-ASCII text outside brackets gives one
/// token per byte.
///
/// \param text The sequence.
/// \returns The tokens in order; empty for an empty text.
/// \throws std::invalid_argument for an unclosed `[`, an empty `[]`, a `]` with no `[`, or a
/// `[` inside a bracketed name. The message gives the 0-based byte offset of the offending
/// bracket (of the `[` for an unclosed or empty name).
std::vector<std::string> tokenize_extended_fasta(std::string_view text);

/// \brief Join tokens into an extended-FASTA sequence.
///
/// A token of one character is written as it is, a longer one in brackets.
///
/// \param tokens The tokens, without brackets.
/// \returns The sequence.
/// \throws std::invalid_argument for an empty token or one holding `[` or `]`, which could
/// not be read back.
std::string format_extended_fasta(const std::vector<std::string>& tokens);

/// \brief The one letter of a token.
///
/// A single character gives itself, an ASCII letter in upper case. A longer token is a residue
/// name and goes through one_letter_code with no MODRES parents, so an unknown name is `'X'`.
///
/// \param token A token, without brackets.
/// \returns The letter.
/// \throws std::invalid_argument for an empty token or one holding `[` or `]`.
char token_letter(const std::string& token);

} // namespace vallis::chem::detail::sequence
